# Uncertainty of molecular-weight averages.
#
# A calibration curve is fitted once, so its error moves neighbouring slices
# together. Treating the residual error as if it applied to every average
# separately overstates the result, most of all for dispersity, where a shared
# shift cancels. These helpers keep that correlation.

#' Keep the parts of a calibration fit needed to propagate its error
#'
#' The fit itself is not stored because its environment can hold a copy of the
#' training data. `unscaled` is the coefficient covariance for a unit error in
#' each standard. `covariance` uses the residual error, so it is absent when the
#' standards leave no residual degrees of freedom.
#' @noRd
.sec_calibration_model <- function(fit, range, extrapolation) {
  model <- list(range = range, extrapolation = extrapolation)

  if (inherits(fit, "gam")) {
    sigma <- sqrt(summary(fit)$scale)
    unscaled <- if (is.finite(sigma) && sigma > 0) stats::vcov(fit) / sigma^2
    model$smooth <- fit$smooth[[1]]
  } else {
    fit_summary <- suppressWarnings(summary(fit))
    sigma <- fit_summary$sigma
    unscaled <- fit_summary$cov.unscaled
    basis <- fit$model[[2]]
    if (inherits(basis, "poly")) {
      model$degree <- max(attr(basis, "degree"))
      model$coefs <- attr(basis, "coefs")
    }
  }
  if (
    is.null(unscaled) ||
      !all(is.finite(unscaled)) ||
      nrow(unscaled) != length(stats::coef(fit))
  ) {
    return(model)
  }
  model$unscaled <- unname(unscaled)

  df <- fit$df.residual
  if (!is.null(df) && is.finite(df) && df > 0 && is.finite(sigma)) {
    model$covariance <- model$unscaled * sigma^2
  }
  model
}

#' Design matrix of the calibration at given elution positions
#'
#' With linear extrapolation the predicted curve follows the tangent at the
#' nearest boundary, so the design matrix does as well.
#' @noRd
.sec_calibration_design <- function(model, location) {
  basis <- function(x) {
    if (!is.null(model$smooth)) {
      cbind(1, mgcv::PredictMat(model$smooth, data.frame(location = x)))
    } else if (is.null(model$coefs)) {
      cbind(1, x)
    } else {
      cbind(1, stats::poly(x, degree = model$degree, coefs = model$coefs))
    }
  }

  if (!identical(model$extrapolation, "linear")) {
    return(unname(basis(location)))
  }
  inside <- pmin(pmax(location, model$range[1]), model$range[2])
  design <- basis(inside)
  delta <- max(diff(model$range), 1) * 1e-6
  for (boundary in model$range) {
    outside <- inside == boundary & location != boundary
    if (any(outside)) {
      probe <- basis(boundary + c(-delta, delta))
      slope <- (probe[2, ] - probe[1, ]) / (2 * delta)
      design[outside, ] <- design[outside, , drop = FALSE] +
        outer(location[outside] - boundary, slope)
    }
  }
  unname(design)
}

#' Detector readings behind each slice
#'
#' Each slice lies between two neighbouring readings. `left` is the index of the
#' lower one and `fraction` is the weight of the upper one.
#' @noRd
.sec_reading_shares <- function(location, readings) {
  readings <- sort(readings)
  left <- findInterval(location, readings, all.inside = TRUE)
  step <- readings[left + 1L] - readings[left]
  list(left = left, fraction = (location - readings[left]) / step)
}

#' Standard uncertainties of Mn, Mw, Mz and dispersity
#'
#' First-order propagation of two independent sources: the calibration fit and
#' white detector noise.
#'
#' @param slices Output of `.sec_mw_slices()`.
#' @param readings Elution positions of the recorded detector signal.
#' @param noise Standard deviation of the detector signal.
#' @param model Output of `.sec_calibration_model()`, or `NULL`.
#' @param calibration_error Optional standard deviation of one standard in
#'   log10(MW), which replaces the residual error of the fit.
#' @param reading_mw Molecular weight at each reading when the curve holds
#'   absolute values, or `NULL` when it holds log10 values.
#' @noRd
.sec_mw_uncertainty <- function(
  slices,
  readings,
  noise,
  model = NULL,
  calibration_error = NULL,
  reading_mw = NULL
) {
  valid <- is.finite(slices$mw) & slices$mw > 0
  mw <- slices$mw[valid]
  weight <- slices$weight[valid]
  width <- unlist(
    lapply(split(slices$location, slices$segment), .sec_segment_widths),
    use.names = FALSE
  )[valid]

  total <- sum(weight)
  first <- weight / mw
  second <- weight * mw
  third <- weight * mw^2
  mn <- total / sum(first)
  mw_average <- sum(second) / total
  mz <- sum(third) / sum(second)

  # Relative change in each average for a relative change in M at each slice.
  by_mass <- cbind(
    mn = first / sum(first),
    mw = second / sum(second),
    mz = 2 * third / sum(third) - second / sum(second)
  )
  # Relative change in each average for a change in weight at each slice.
  by_weight <- cbind(
    mn = 1 / total - (1 / mw) / sum(first),
    mw = mw / sum(second) - 1 / total,
    mz = mw^2 / sum(third) - mw / sum(second)
  )
  # Negative readings are clipped to zero, and a small change leaves them there.
  by_weight[weight == 0, ] <- 0
  with_dispersity <- function(x) cbind(x, dispersity = x[, "mw"] - x[, "mn"])

  # A boundary slice is interpolated between two readings, so its noise is
  # theirs. Collect every slice's effect on the reading it came from.
  shares <- .sec_reading_shares(slices$location[valid], readings)
  by_reading <- rowsum(
    rbind(
      with_dispersity(by_weight) * width * (1 - shares$fraction),
      with_dispersity(by_weight) * width * shares$fraction
    ),
    c(shares$left, shares$left + 1L)
  )
  noise_variance <- colSums(by_reading^2) * noise^2

  covariance <- if (is.null(calibration_error)) {
    model$covariance
  } else if (!is.null(model$unscaled)) {
    model$unscaled * calibration_error^2
  }
  if (is.null(covariance)) {
    # Without a fit only a shift common to every slice can be described. It
    # cancels in Mw/Mn, so it carries no information about dispersity.
    shared <- log(10) * calibration_error
    calibration_variance <- c(
      mn = shared^2,
      mw = shared^2,
      mz = shared^2,
      dispersity = NA_real_
    )
  } else {
    # Slices at a limit interpolate the recorded curve, so their error does too.
    design <- .sec_calibration_design(model, sort(readings))
    lower <- 1 - shares$fraction
    upper <- shares$fraction
    if (!is.null(reading_mw)) {
      # Interpolating M and not log(M) weights each end by its share of M.
      reading_mw <- reading_mw[order(readings)]
      lower <- ifelse(lower == 0, 0, lower * reading_mw[shares$left] / mw)
      upper <- ifelse(upper == 0, 0, upper * reading_mw[shares$left + 1L] / mw)
    }
    design <- design[shares$left, , drop = FALSE] *
      lower +
      design[shares$left + 1L, , drop = FALSE] * upper
    gradient <- log(10) * crossprod(design, with_dispersity(by_mass))
    calibration_variance <- colSums(gradient * (covariance %*% gradient))
  }

  relative <- sqrt(pmax(calibration_variance, 0) + noise_variance)
  stats::setNames(
    relative * c(mn, mw_average, mz, mw_average / mn),
    paste0(c("mn", "mw", "mz", "dispersity"), "_uncertainty")
  )
}
