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

#' Validate a non-negative relative uncertainty scalar
#' @noRd
.sec_validate_rel_error <- function(value, name) {
  if (
    !is.numeric(value) ||
      length(value) != 1L ||
      !is.finite(value) ||
      value < 0
  ) {
    cli::cli_abort("{.arg {name}} must be a single non-negative finite number.")
  }
  as.numeric(value)
}

#' Build absolute light-scattering uncertainty metadata for a tagged MW curve
#'
#' When concentration comes from a calibrated RI detector sharing the same
#' `dn/dc`, K * c scales linearly with `dn/dc` (sensitivity = -1). When
#' concentration is independent of `dn/dc` (e.g. injected-mass normalization
#' or UV), K * c scales with `(dn/dc)^2` (sensitivity = -2).
#' @noRd
.sec_absolute_uncertainty_meta <- function(
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = 0,
  injection_mass_rel_error = 0,
  dn_dc_in_concentration = FALSE,
  slice_rel_se = NULL
) {
  dn_dc_rel_error <- .sec_validate_rel_error(dn_dc_rel_error, "dn_dc_rel_error")
  calibration_constant_rel_error <- .sec_validate_rel_error(
    calibration_constant_rel_error,
    "calibration_constant_rel_error"
  )
  injection_mass_rel_error <- .sec_validate_rel_error(
    injection_mass_rel_error,
    "injection_mass_rel_error"
  )
  dn_dc_sensitivity <- if (isTRUE(dn_dc_in_concentration)) 1 else 2

  sys_rel <- sqrt(
    calibration_constant_rel_error^2 +
      (dn_dc_sensitivity * dn_dc_rel_error)^2 +
      injection_mass_rel_error^2
  )

  list(
    systematic_rel_error = sys_rel,
    dn_dc_rel_error = dn_dc_rel_error,
    dn_dc_sensitivity = dn_dc_sensitivity,
    calibration_constant_rel_error = calibration_constant_rel_error,
    injection_mass_rel_error = injection_mass_rel_error,
    slice_rel_se = slice_rel_se
  )
}

#' Standard uncertainties of Mn, Mw, Mz and dispersity
#'
#' First-order ISO GUM propagation combining:
#' - Conventional calibration fit covariance (when present), OR
#' - Absolute light-scattering systematic calibration errors (detector
#'   constants, dn/dc with concentration coupling, injected mass — cancelling
#'   in dispersity) plus per-slice random scattering/angular errors, AND
#' - Concentration detector noise.
#'
#' @param slices Output of `.sec_mw_slices()`.
#' @param readings Elution positions of the recorded detector signal.
#' @param noise Standard deviation of the detector signal.
#' @param model Output of `.sec_calibration_model()` or absolute-uncertainty
#'   calibration metadata, or `NULL`.
#' @param calibration_error Optional standard deviation of one standard in
#'   log10(MW), which replaces the residual error of the fit.
#' @param reading_mw Molecular weight at each reading when the curve holds
#'   absolute values, or `NULL` when it holds log10 values.
#' @param row_index Injection row index (used to select per-injection
#'   `slice_rel_se` when present).
#' @noRd
.sec_mw_uncertainty <- function(
  slices,
  readings,
  noise,
  model = NULL,
  calibration_error = NULL,
  reading_mw = NULL,
  row_index = 1L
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

  abs_meta <- if (is.list(model)) model$absolute_uncertainty else NULL

  if (!is.null(abs_meta) && is.null(calibration_error)) {
    # Correlated multiplicative shift moves all slices together, so it adds to
    # Mn, Mw, Mz and cancels exactly in dispersity = Mw / Mn.
    sys <- abs_meta$systematic_rel_error %||% 0
    calibration_variance <- c(
      mn = sys^2,
      mw = sys^2,
      mz = sys^2,
      dispersity = 0
    )

    # Per-slice random scattering/angular fit standard errors (independent across
    # original readings, so they DO contribute to dispersity as well as Mn, Mw, Mz).
    # Propagate gradients back to the original readings and sum shared boundary
    # contributions before squaring, weighting by reading-to-slice MW ratios.
    slice_se_list <- abs_meta$slice_rel_se
    if (is.list(slice_se_list) && length(slice_se_list) >= row_index) {
      se_readings <- slice_se_list[[row_index]]
      if (is.numeric(se_readings) && length(se_readings) == length(readings)) {
        ord_r <- order(readings)
        se_ord <- se_readings[ord_r]
        se_ord[!is.finite(se_ord) | se_ord < 0] <- 0
        lower <- 1 - shares$fraction
        upper <- shares$fraction
        if (!is.null(reading_mw)) {
          reading_mw_ord <- reading_mw[ord_r]
          lower <- ifelse(
            lower == 0 | !is.finite(reading_mw_ord[shares$left]),
            0,
            lower * reading_mw_ord[shares$left] / mw
          )
          upper <- ifelse(
            upper == 0 | !is.finite(reading_mw_ord[shares$left + 1L]),
            0,
            upper * reading_mw_ord[shares$left + 1L] / mw
          )
        }
        bm_disp <- with_dispersity(by_mass)
        by_reading_se <- rowsum(
          rbind(
            bm_disp * lower * se_ord[shares$left],
            bm_disp * upper * se_ord[shares$left + 1L]
          ),
          c(shares$left, shares$left + 1L)
        )
        calibration_variance <- calibration_variance + colSums(by_reading_se^2)
      }
    }
  } else {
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
        upper <- ifelse(
          upper == 0,
          0,
          upper * reading_mw[shares$left + 1L] / mw
        )
      }
      design <- design[shares$left, , drop = FALSE] *
        lower +
        design[shares$left + 1L, , drop = FALSE] * upper
      gradient <- log(10) * crossprod(design, with_dispersity(by_mass))
      calibration_variance <- colSums(gradient * (covariance %*% gradient))
    }
  }

  relative <- sqrt(pmax(calibration_variance, 0) + noise_variance)
  stats::setNames(
    relative * c(mn, mw_average, mz, mw_average / mn),
    paste0(c("mn", "mw", "mz", "dispersity"), "_uncertainty")
  )
}

#' Build an ISO GUM Uncertainty Budget for Light-Scattering SEC Molar Mass
#'
#' Summarizes the relative contributions of `dn/dc` uncertainty (accounting for
#' whether concentration shares `dn/dc`), detector calibration constant
#' uncertainty, injected-mass uncertainty, and detector/angular random noise
#' to the combined standard uncertainty of \eqn{M_w}.
#'
#' @param dn_dc_rel_error Relative standard uncertainty of `dn/dc` (e.g. `0.02`
#'   for 2%). Default is `0`.
#' @param calibration_constant_rel_error Relative standard uncertainty of the
#'   scattering calibration constant. Default is `0`.
#' @param injection_mass_rel_error Relative standard uncertainty of injected
#'   mass (when concentration relies on injected mass). Default is `0`.
#' @param random_mw_rel_error Relative standard uncertainty of \eqn{M_w} from
#'   detector noise and slice angular fits. Default is `0`.
#' @param dn_dc_in_concentration Logical. `TRUE` if concentration comes from a
#'   calibrated RI detector sharing the same `dn/dc` (sensitivity = 1); `FALSE`
#'   if concentration is independent of `dn/dc`, e.g., UV or injected-mass
#'   normalization (sensitivity = 2).
#'
#' @return A tibble of class `sec_uncertainty_budget` with one row per source
#'   plus a `"combined"` summary row, giving `source`, `relative_input_sd`,
#'   `sensitivity`, `relative_mw_contribution`, `variance_share_pct`, and
#'   `cancels_in_dispersity`.
#'
#' @family sec-qc
#' @seealso [step_sec_mals()], [step_sec_triple_detection()],
#'   [step_sec_mw_averages()]
#' @export
measure_sec_uncertainty_budget <- function(
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = 0,
  injection_mass_rel_error = 0,
  random_mw_rel_error = 0,
  dn_dc_in_concentration = FALSE
) {
  u_dndc <- .sec_validate_rel_error(dn_dc_rel_error, "dn_dc_rel_error")
  u_cal <- .sec_validate_rel_error(
    calibration_constant_rel_error,
    "calibration_constant_rel_error"
  )
  u_mass <- .sec_validate_rel_error(
    injection_mass_rel_error,
    "injection_mass_rel_error"
  )
  u_rand <- .sec_validate_rel_error(random_mw_rel_error, "random_mw_rel_error")
  s_dndc <- if (isTRUE(dn_dc_in_concentration)) 1 else 2

  sources <- c(
    "dn_dc",
    "calibration_constant",
    "injection_mass",
    "detector_and_angular_noise"
  )
  inputs <- c(u_dndc, u_cal, u_mass, u_rand)
  sens <- c(s_dndc, 1, 1, 1)
  contrib <- inputs * sens
  var_total <- sum(contrib^2)
  shares <- if (var_total > 0) 100 * contrib^2 / var_total else rep(0, 4L)
  cancels <- c(TRUE, TRUE, TRUE, FALSE)

  out <- tibble::tibble(
    source = c(sources, "combined"),
    relative_input_sd = c(inputs, NA_real_),
    sensitivity = c(sens, NA_real_),
    relative_mw_contribution = c(contrib, sqrt(var_total)),
    variance_share_pct = c(shares, if (var_total > 0) 100 else 0),
    cancels_in_dispersity = c(cancels, NA)
  )
  class(out) <- c("sec_uncertainty_budget", class(out))
  out
}
