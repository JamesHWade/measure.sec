# ==============================================================================
# step_sec_band_broadening
#
# Axial dispersion (band broadening) correction for SEC
# ==============================================================================

#' Band Broadening Correction for SEC
#'
#' `step_sec_band_broadening()` creates a *specification* of a recipe step that
#' corrects for axial dispersion (band broadening) in SEC chromatograms. This
#' improves the accuracy of molecular weight distribution measurements.
#'
#' @param recipe A recipe object.
#' @param measures Character vector of measure column names to process.
#'   If `NULL`, all measure columns will be processed.
#' @param method Correction method. One of:
#'   - `"tung"` (default): Tung's linear correction
#'   - `"emg"`: Exponentially Modified Gaussian deconvolution
#' @param sigma Spreading parameter (standard deviation of the instrumental
#'   broadening function) in the same units as the location axis (typically
#'   minutes or mL). If `NULL`, must provide `calibration_peak`.
#' @param calibration_peak A `measure_tbl` or data frame with `location` and
#'   `value` columns representing a narrow standard peak used to estimate sigma.
#' @param tau Exponential time constant for EMG method. If `NULL` with EMG

#'   method, estimated from `calibration_peak`.
#' @param iterations Number of passes. Default is 1. Further passes remove the
#'   error left by the first one, and add noise. See Details.
#' @param damping Fraction of the correction to apply in each pass, above 0 and
#'   up to 1. Default is 1, the full correction.
#' @param role Role for generated columns.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with the new step added.
#'
#' @details
#' Band broadening in SEC occurs due to:
#' \itemize{
#'   \item Axial diffusion during elution
#'   \item Non-ideal column packing
#'   \item Extra-column volume (tubing, connections, detector cell)
#' }
#'
#' This causes:
#' \itemize{
#'   \item Artificially broadened peaks
#'   \item Underestimated Mn (number-average MW)
#'   \item Overestimated dispersity (Mw/Mn)
#' }
#'
#' The observed chromatogram F(V) is related to the true distribution W(V) by:
#' \deqn{F(V) = \int W(V') G(V - V') dV'}
#'
#' where G is the spreading function.
#'
#' **Tung's Method** (default):
#'
#' G is a Gaussian with standard deviation sigma. Tung's linear correction keeps
#' the first two terms of the expansion of this integral:
#' \deqn{W(V) \approx F(V) - \frac{\sigma^2}{2} \frac{d^2 F(V)}{dV^2}}
#'
#' A second derivative taken from neighboring readings is mostly noise. The step
#' finds the same term by broadening the observed chromatogram again. With
#' \eqn{D = F - G * F}, the part that broadening takes away, where \eqn{*} is
#' convolution:
#' \deqn{-\frac{\sigma^2}{2} \frac{d^2 F}{dV^2} \approx D + \frac{1}{2}(D - G * D)}
#'
#' This removes exactly \eqn{\sigma^2} from the peak variance. The peak shape is
#' approximate, and the approximation is good when sigma is small compared with
#' the peak width.
#'
#' With `iterations > 1`, each further pass broadens the current estimate with G,
#' compares it with the observed chromatogram and adds the difference. The
#' estimate then approaches the signal that G would broaden into the observed
#' one, and the peak variance stays correct. `damping` below 1 applies only part
#' of the correction: after `n` passes, `1 - (1 - damping)^n` of the variance has
#' been removed.
#'
#' **EMG Method**:
#'
#' G is an Exponentially Modified Gaussian, which also describes tailing. One pass
#' moves the peak back by tau and removes \eqn{\sigma^2 + \tau^2} from its
#' variance. It adds all of \eqn{D - G * D} instead of half, because a tail shifts
#' the peak as well as widening it. Further passes work as they do for Tung's
#' method.
#'
#' **Noise**:
#'
#' Every pass adds noise, so use the fewest that change the result. Noise grows at
#' most `1 + damping * (iterations + 0.5)` times with Tung's method and
#' `1 + damping * (iterations + 1)` times with the EMG method. With default
#' settings that is 2.5 and 3 times.
#'
#' **Sigma Determination**:
#'
#' The spreading parameter sigma should be determined from a narrow molecular
#' weight standard (e.g., polystyrene with PDI < 1.05). Use [estimate_sigma()]
#' to calculate sigma from such a standard.
#'
#' @note
#' \itemize{
#'   \item Correction is applied to the signal, not to molecular weight values
#'   \item Large corrections (> 50% change in peak width) may indicate
#'     unreliable sigma or poor chromatographic conditions
#'   \item This step preserves the area under the curve (mass conservation)
#' }
#'
#' @references
#' Tung, L. H. (1966). Method of calculating molecular weight distribution
#' function from gel permeation chromatograms. Journal of Applied Polymer
#' Science, 10(3), 375-385.
#'
#' @family sec-chromatography
#' @seealso [estimate_sigma()] for determining the spreading parameter
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # A chromatogram whose peak has a standard deviation of 0.30 mL
#' volume <- seq(8, 12, by = 0.02)
#' run <- data.frame(
#'   sample_id = "A",
#'   volume = volume,
#'   ri_signal = exp(-(volume - 10)^2 / (2 * 0.3^2))
#' )
#'
#' rec <- recipe(ri_signal + volume ~ sample_id, data = run) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(volume),
#'     col_name = "ri"
#'   )
#'
#' # Using a known sigma value
#' result <- rec |>
#'   step_sec_band_broadening(sigma = 0.1) |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' # The peak is narrower: sqrt(0.30^2 - 0.10^2) is 0.28
#' estimate_sigma(result$ri[[1]], method = "moments")$sigma
#'
#' # Estimating sigma from a narrow standard
#' standard <- new_measure_tbl(
#'   location = volume,
#'   value = exp(-(volume - 10)^2 / (2 * 0.1^2))
#' )
#' rec |>
#'   step_sec_band_broadening(calibration_peak = standard) |>
#'   prep() |>
#'   bake(new_data = NULL)
step_sec_band_broadening <- function(
  recipe,
  measures = NULL,
  method = c("tung", "emg"),
  sigma = NULL,
  calibration_peak = NULL,
  tau = NULL,
  iterations = 1,
  damping = 1,
  role = NA,
  trained = FALSE,

  skip = FALSE,
  id = recipes::rand_id("sec_band_broadening")
) {
  method <- match.arg(method)

  # Validate inputs

  if (is.null(sigma) && is.null(calibration_peak)) {
    cli::cli_abort(
      c(
        "Either {.arg sigma} or {.arg calibration_peak} must be provided.",
        "i" = "Use {.fn estimate_sigma} on a narrow standard to determine sigma."
      )
    )
  }

  if (!is.null(sigma)) {
    if (!is.numeric(sigma) || length(sigma) != 1 || sigma <= 0) {
      cli::cli_abort("{.arg sigma} must be a positive numeric value.")
    }
  }

  if (!is.numeric(iterations) || iterations < 1) {
    cli::cli_abort("{.arg iterations} must be a positive integer.")
  }

  if (
    !is.numeric(damping) || length(damping) != 1 || damping <= 0 || damping > 1
  ) {
    cli::cli_abort("{.arg damping} must be between 0 and 1.")
  }

  if (!is.null(tau)) {
    if (!is.numeric(tau) || length(tau) != 1 || tau <= 0) {
      cli::cli_abort("{.arg tau} must be a positive numeric value.")
    }
  }

  recipes::add_step(
    recipe,
    step_sec_band_broadening_new(
      measures = measures,
      method = method,
      sigma = sigma,
      calibration_peak = calibration_peak,
      tau = tau,
      iterations = as.integer(iterations),
      damping = damping,
      estimated_sigma = NULL,
      estimated_tau = NULL,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_band_broadening_new <- function(
  measures,
  method,
  sigma,
  calibration_peak,
  tau,
  iterations,
  damping,
  estimated_sigma,
  estimated_tau,
  role,
  trained,
  skip,
  id
) {
  recipes::step(
    subclass = "sec_band_broadening",
    measures = measures,
    method = method,
    sigma = sigma,
    calibration_peak = calibration_peak,
    tau = tau,
    iterations = iterations,
    damping = damping,
    estimated_sigma = estimated_sigma,
    estimated_tau = estimated_tau,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' @export
prep.step_sec_band_broadening <- function(x, training, info = NULL, ...) {
  check_for_measure(training)

  # Resolve which columns to process
  if (is.null(x$measures)) {
    measure_cols <- find_measure_cols(training)
  } else {
    measure_cols <- x$measures
  }

  # Estimate sigma from calibration peak if not provided
  if (is.null(x$sigma) && !is.null(x$calibration_peak)) {
    sigma_result <- estimate_sigma(x$calibration_peak)
    estimated_sigma <- sigma_result$sigma
    estimated_tau <- sigma_result$tau

    cli::cli_inform(
      c(
        "i" = "Estimated spreading parameters from calibration peak:",
        "*" = "sigma = {round(estimated_sigma, 4)}",
        "*" = "tau = {round(estimated_tau, 4)}"
      )
    )
  } else {
    estimated_sigma <- x$sigma
    estimated_tau <- x$tau
  }

  # Warn if sigma seems too large
  # Check against first sample to estimate relative correction
  if (length(measure_cols) > 0) {
    first_col <- training[[measure_cols[1]]]
    if (length(first_col) > 0) {
      first_peak <- first_col[[1]]
      peak_width <- .estimate_peak_width(first_peak$location, first_peak$value)

      if (!is.na(peak_width) && estimated_sigma > 0.5 * peak_width) {
        cli::cli_warn(
          c(
            "Sigma ({round(estimated_sigma, 4)}) is > 50% of peak width ({round(peak_width, 4)}).",
            "i" = "This may indicate poor chromatographic conditions or incorrect sigma.",
            "i" = "Consider verifying sigma with a narrow standard."
          )
        )
      }
    }
  }

  step_sec_band_broadening_new(
    measures = measure_cols,
    method = x$method,
    sigma = x$sigma,
    calibration_peak = x$calibration_peak,
    tau = x$tau,
    iterations = x$iterations,
    damping = x$damping,
    estimated_sigma = estimated_sigma,
    estimated_tau = estimated_tau,
    role = x$role,
    trained = TRUE,
    skip = x$skip,
    id = x$id
  )
}

#' @export
bake.step_sec_band_broadening <- function(object, new_data, ...) {
  sigma <- object$estimated_sigma
  tau <- object$estimated_tau

  method <- object$method
  iterations <- object$iterations
  damping <- object$damping

  # Validate sigma is available and valid
  if (is.null(sigma) || is.na(sigma)) {
    cli::cli_abort(
      c(
        "Band broadening correction failed: sigma not available.",
        "i" = "This indicates a problem during prep(). Check calibration peak data."
      )
    )
  }

  if (!is.numeric(sigma) || sigma <= 0) {
    cli::cli_abort(
      c(
        "Invalid sigma value: {sigma}",
        "i" = "Sigma must be a positive number."
      )
    )
  }

  for (col in object$measures) {
    new_data[[col]] <- new_measure_list(
      purrr::map(new_data[[col]], function(m) {
        corrected <- .apply_band_broadening_correction(
          location = m$location,
          value = m$value,
          sigma = sigma,
          tau = tau,
          method = method,
          iterations = iterations,
          damping = damping
        )
        new_measure_tbl(location = m$location, value = corrected)
      })
    )
  }

  tibble::as_tibble(new_data)
}

#' @export
print.step_sec_band_broadening <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  title <- paste0("SEC band broadening correction (", x$method, ")")

  if (x$trained) {
    sigma_val <- x$estimated_sigma %||% x$sigma
    cat(title, ", sigma = ", round(sigma_val, 4), sep = "")
  } else {
    cat(title)
  }
  cat("\n")
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_band_broadening <- function(x, ...) {
  tibble::tibble(
    method = x$method,
    sigma = x$estimated_sigma %||% x$sigma %||% NA_real_,
    tau = x$estimated_tau %||% x$tau %||% NA_real_,
    iterations = x$iterations,
    damping = x$damping,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_band_broadening <- function(x, ...) {
  c("measure.sec", "measure")
}

# ==============================================================================
# Sigma estimation
# ==============================================================================

#' Estimate Spreading Parameter from Narrow Standard
#'
#' Estimates the instrumental spreading parameter (sigma) from a narrow
#' molecular weight standard peak. This sigma value can then be used in
#' `step_sec_band_broadening()` to correct for band broadening.
#'
#' @param peak A `measure_tbl` or data frame with `location` and `value`
#'   columns representing a chromatographic peak from a narrow MW standard.
#' @param method Method for sigma estimation:
#'   - `"gaussian"` (default): Fit a Gaussian and extract sigma
#'   - `"fwhm"`: Calculate from full width at half maximum (sigma = FWHM / 2.355)
#'   - `"moments"`: Calculate from second moment of the peak
#'
#' @return A list with components:
#'   \describe{
#'     \item{sigma}{The estimated spreading parameter (Gaussian std dev)}
#'     \item{tau}{Exponential tail parameter (for EMG model), NA if not applicable}
#'     \item{fwhm}{Full width at half maximum}
#'     \item{asymmetry}{Peak asymmetry factor (> 1 indicates tailing)}
#'     \item{method}{The method that gave `sigma`. This is `"fwhm"` when a
#'       Gaussian fit was requested but did not converge}
#'   }
#'
#' @details
#' The spreading parameter sigma represents the standard deviation of the
#' instrumental broadening function, assumed to be approximately Gaussian.
#'
#' For best results, use a narrow polydispersity standard (PDI < 1.05) run
#' under the same conditions as your samples.
#'
#' **Method Details:**
#' \itemize{
#'   \item **gaussian**: Fits a Gaussian function to the peak using nonlinear
#'     least squares. Most accurate for symmetric peaks.
#'   \item **fwhm**: Uses the relationship sigma = FWHM / 2.355 for a Gaussian.
#'     Fast and robust but assumes symmetric peak.
#'   \item **moments**: Calculates sigma from the second central moment.
#'     Accounts for asymmetry but sensitive to baseline.
#' }
#'
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # A narrow standard whose peak has a standard deviation of 0.10 mL
#' volume <- seq(8, 12, by = 0.02)
#' standard <- new_measure_tbl(
#'   location = volume,
#'   value = exp(-(volume - 10)^2 / (2 * 0.1^2))
#' )
#'
#' sigma_result <- estimate_sigma(standard)
#' sigma_result$sigma
#'
#' # Use in band broadening correction
#' # A chromatogram whose peak has a standard deviation of 0.30 mL
#' run <- data.frame(
#'   sample_id = "A",
#'   volume = volume,
#'   ri_signal = exp(-(volume - 10)^2 / (2 * 0.3^2))
#' )
#'
#' result <- recipe(ri_signal + volume ~ sample_id, data = run) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(volume),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_band_broadening(sigma = sigma_result$sigma) |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' # The peak is narrower: sqrt(0.30^2 - 0.10^2) is 0.28
#' estimate_sigma(result$ri[[1]], method = "moments")$sigma
estimate_sigma <- function(peak, method = c("gaussian", "fwhm", "moments")) {
  method <- match.arg(method)

  # Extract location and value

  if (inherits(peak, "measure_tbl") || inherits(peak, "data.frame")) {
    if (!all(c("location", "value") %in% names(peak))) {
      cli::cli_abort(
        "{.arg peak} must have {.val location} and {.val value} columns."
      )
    }
    x <- peak$location
    y <- peak$value
  } else {
    cli::cli_abort(
      "{.arg peak} must be a measure_tbl or data frame."
    )
  }

  # Remove NAs
  valid <- !is.na(x) & !is.na(y)
  x <- x[valid]
  y <- y[valid]

  if (length(x) < 5) {
    cli::cli_abort("Peak must have at least 5 valid data points.")
  }

  # Normalize to positive values with baseline near zero
  y_min <- min(y)
  y <- y - y_min

  # Find peak maximum
  max_idx <- which.max(y)
  x_max <- x[max_idx]
  y_max <- y[max_idx]

  # Calculate FWHM
  half_max <- y_max / 2
  left_idx <- max(1, max_idx - 1)
  right_idx <- min(length(y), max_idx + 1)

  # Find left crossing
  for (i in seq(max_idx, 1)) {
    if (y[i] < half_max) {
      left_idx <- i
      break
    }
  }
  # Interpolate for more accurate position
  if (left_idx < max_idx && left_idx > 1) {
    denom_left <- y[left_idx + 1] - y[left_idx]
    if (abs(denom_left) > .Machine$double.eps) {
      x_left <- x[left_idx] +
        (half_max - y[left_idx]) /
          denom_left *
          (x[left_idx + 1] - x[left_idx])
    } else {
      x_left <- x[left_idx]
    }
  } else {
    x_left <- x[left_idx]
  }

  # Find right crossing
  for (i in seq(max_idx, length(y))) {
    if (y[i] < half_max) {
      right_idx <- i
      break
    }
  }
  # Interpolate
  if (right_idx > max_idx && right_idx > 1) {
    denom_right <- y[right_idx] - y[right_idx - 1]
    if (abs(denom_right) > .Machine$double.eps) {
      x_right <- x[right_idx - 1] +
        (half_max - y[right_idx - 1]) /
          denom_right *
          (x[right_idx] - x[right_idx - 1])
    } else {
      x_right <- x[right_idx]
    }
  } else {
    x_right <- x[right_idx]
  }

  fwhm <- abs(x_right - x_left)

  # Calculate asymmetry (right width / left width at 10% height)
  tenth_max <- y_max * 0.1
  left_10 <- x[max_idx]
  right_10 <- x[max_idx]

  for (i in seq(max_idx, 1)) {
    if (y[i] < tenth_max) {
      left_10 <- x[i]
      break
    }
  }
  for (i in seq(max_idx, length(y))) {
    if (y[i] < tenth_max) {
      right_10 <- x[i]
      break
    }
  }

  asymmetry <- if (abs(x_max - left_10) > .Machine$double.eps) {
    abs(right_10 - x_max) / abs(x_max - left_10)
  } else {
    1.0
  }

  # Estimate sigma based on method
  if (method == "fwhm") {
    sigma <- fwhm / 2.355 # FWHM = 2 * sqrt(2 * ln(2)) * sigma
    tau <- NA_real_
  } else if (method == "moments") {
    # Second central moment
    total_area <- sum(y, na.rm = TRUE)
    if (total_area > 0) {
      mean_x <- sum(x * y, na.rm = TRUE) / total_area
      var_x <- sum((x - mean_x)^2 * y, na.rm = TRUE) / total_area
      sigma <- sqrt(var_x)
    } else {
      sigma <- fwhm / 2.355
    }
    tau <- NA_real_
  } else {
    # Gaussian fit
    # Starting values
    start_sigma <- fwhm / 2.355

    # `nls()` divides its convergence criterion by the residual size, so it never
    # converges on an exact peak. `scaleOffset` adds a small floor to that size.
    # Heights are relative to the maximum so the floor suits any detector unit.
    fit <- tryCatch(
      stats::nls(
        y ~ amplitude * exp(-(x - mu)^2 / (2 * sigma^2)),
        data = data.frame(x = x, y = y / y_max),
        start = list(amplitude = 1, mu = x_max, sigma = start_sigma),
        control = stats::nls.control(maxiter = 100, scaleOffset = 1e-6)
      ),
      error = function(e) NULL
    )

    if (!is.null(fit)) {
      sigma <- abs(stats::coef(fit)["sigma"])
    } else {
      # Fall back to FWHM method
      cli::cli_warn(
        "Gaussian fit failed; using FWHM method instead."
      )
      sigma <- start_sigma
      method <- "fwhm"
    }
    tau <- NA_real_
  }

  # For EMG, estimate tau from asymmetry if peak is tailed
  if (asymmetry > 1.2) {
    # Approximate: tau ~ (asymmetry - 1) * sigma for mild tailing
    tau <- (asymmetry - 1) * sigma * 0.5
  }

  list(
    sigma = as.numeric(sigma),
    tau = as.numeric(tau),
    fwhm = fwhm,
    asymmetry = asymmetry,
    method = method
  )
}

# ==============================================================================
# Internal correction functions
# ==============================================================================

#' Apply band broadening correction to a single chromatogram
#' @noRd
.apply_band_broadening_correction <- function(
  location,
  value,
  sigma,
  tau,
  method,
  iterations,
  damping
) {
  missing <- is.na(value)

  if (sum(!missing) < 10) {
    cli::cli_warn(
      "Chromatogram has fewer than 10 points; skipping band broadening correction."
    )
    return(value)
  }

  # Store original for area conservation check
  original_area <- sum(value, na.rm = TRUE)

  # Calculate spacing (assume uniform)
  dx <- mean(diff(location), na.rm = TRUE)

  if (is.na(dx) || !is.finite(dx) || dx <= 0) {
    cli::cli_warn(
      c(
        "Invalid location spacing (dx = {dx}).",
        "i" = "Skipping band broadening correction."
      )
    )
    return(value)
  }

  if (method == "tung") {
    tau <- NULL
  } else if (!.has_usable_tau(sigma, tau)) {
    cli::cli_warn(
      c(
        "EMG method requested but tau is unavailable or too small.",
        "i" = "Falling back to Tung's method for band broadening correction."
      )
    )
    tau <- NULL
  }

  # Broadening spreads a missing reading over its neighbors, so bridge the gap
  # for the calculation only
  if (any(missing)) {
    value <- stats::approx(
      which(!missing),
      value[!missing],
      seq_along(value),
      rule = 2
    )$y
  }
  kernel <- .broadening_kernel(sigma, dx, tau)
  corrected <- .remove_broadening(
    value,
    kernel,
    iterations,
    damping,
    shifted = !is.null(tau)
  )
  corrected[missing] <- NA_real_

  # Preserve area (mass conservation)
  corrected_area <- sum(corrected, na.rm = TRUE)
  if (abs(corrected_area) > .Machine$double.eps) {
    corrected <- corrected * (original_area / corrected_area)
  }

  # Ensure non-negative (physical constraint for concentration)
  # Judge clipping by area. Tails around zero can hold most of the points and
  # almost none of the signal.
  clipped_area <- -sum(corrected[corrected < 0], na.rm = TRUE)
  if (clipped_area > 0.01 * abs(original_area)) {
    pct_clipped <- signif(100 * clipped_area / abs(original_area), 2)
    cli::cli_warn(
      c(
        "Clipped negative values equal to {pct_clipped}% of the peak area.",
        "i" = "This may indicate over-correction or amplified noise. Consider reducing sigma or damping."
      )
    )
  }
  corrected[corrected < 0] <- 0

  corrected
}

#' Whether the EMG method has a usable exponential time constant
#'
#' Without one the correction falls back to Tung's method.
#' @noRd
.has_usable_tau <- function(sigma, tau) {
  !is.null(tau) && !is.na(tau) && tau >= sigma * 0.1
}

#' Remove broadening by adding back what it takes away
#'
#' The first pass is Tung's second derivative term. With G the broadening, that
#' term is -log(G) applied to the signal, or (1 - G) + (1 - G)^2 / 2 up to third
#' order. Broadening only averages, so this cannot amplify noise without limit as
#' differences between neighboring readings do.
#'
#' A tail also shifts the peak. Tung's term then removes the shift but takes tau^2
#' too much from the variance. 1 / G = 1 + (1 - G) + (1 - G)^2 + ... gets both
#' right, so a `shifted` kernel needs the whole second term.
#'
#' Repeating the first pass would subtract the broadening again from a signal that
#' no longer has it, so later passes add back what the current estimate, once
#' broadened, fails to explain (Van Cittert).
#' @noRd
.remove_broadening <- function(
  value,
  kernel,
  iterations,
  damping,
  shifted = FALSE
) {
  lost <- value - .broaden(value, kernel)
  second <- if (shifted) 1 else 0.5
  corrected <- value +
    damping * (lost + second * (lost - .broaden(lost, kernel)))

  for (iter in seq_len(iterations - 1)) {
    unexplained <- value - .broaden(corrected, kernel)
    corrected <- corrected + damping * unexplained
  }

  corrected
}

#' Weights of the spreading function at steps of dx
#'
#' A Gaussian of standard deviation sigma, followed by an exponential tail toward
#' later elution when tau is given. The weights cover equal distances before and
#' after zero.
#' @noRd
.broadening_kernel <- function(sigma, dx, tau = NULL) {
  half <- ceiling(6 * max(sigma / dx, 2))
  steps <- seq(-half, half)
  # Sampling a Gaussian narrower than the spacing loses most of its variance. The
  # discrete Gaussian keeps variance sigma^2 at any spacing.
  kernel <- if (sigma >= dx) {
    stats::dnorm(steps * dx, sd = sigma)
  } else {
    besselI((sigma / dx)^2, abs(steps), expon.scaled = TRUE)
  }

  if (!is.null(tau)) {
    # Share of the exponential within half a step of each reading
    length_tail <- ceiling(15 * tau / dx)
    edges <- c(0, (seq(0, length_tail) + 0.5) * dx)
    tail <- diff(stats::pexp(edges, rate = 1 / tau))
    # `convolve()` reverses its second argument
    kernel <- stats::convolve(kernel, rev(tail), type = "open")
    kernel <- c(rep(0, length_tail), kernel)
  }

  kernel / sum(kernel)
}

#' Broaden a signal with a kernel from `.broadening_kernel()`
#'
#' The ends are extended with their own values, so a constant offset is unchanged.
#' @noRd
.broaden <- function(value, kernel) {
  half <- (length(kernel) - 1) / 2
  n <- length(value)
  padded <- c(rep(value[1], half), value, rep(value[n], half))
  broadened <- stats::filter(padded, kernel, sides = 2)
  as.numeric(broadened)[seq(half + 1, half + n)]
}

#' Estimate peak width from chromatogram
#' @noRd
.estimate_peak_width <- function(location, value) {
  if (length(value) < 5 || all(is.na(value))) {
    return(NA_real_)
  }

  value <- value - min(value, na.rm = TRUE)
  max_val <- max(value, na.rm = TRUE)

  if (max_val <= 0) {
    return(NA_real_)
  }

  half_max <- max_val / 2
  max_idx <- which.max(value)

  # Find left and right crossings
  left_x <- location[1]
  right_x <- location[length(location)]

  for (i in seq(max_idx, 1)) {
    if (value[i] < half_max) {
      left_x <- location[i]
      break
    }
  }

  for (i in seq(max_idx, length(value))) {
    if (value[i] < half_max) {
      right_x <- location[i]
      break
    }
  }

  abs(right_x - left_x)
}
