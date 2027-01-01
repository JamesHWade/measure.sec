# ==============================================================================
# step_sec_broad_standard
#
# Calibration using broad/polydisperse molecular weight standards
# ==============================================================================

#' Broad Standard Calibration for SEC/GPC
#'
#' `step_sec_broad_standard()` creates a *specification* of a recipe step that
#' fits a calibration curve using a polydisperse (broad) molecular weight
#' standard with known Mn and Mw values.
#'
#' @param recipe A recipe object.
#' @param measures Character vector of measure columns to apply calibration to.
#'   If `NULL`, uses all measure columns.
#' @param broad_standard A data frame containing the broad standard chromatogram:
#'   - `location` (or `time`, `volume`, `retention`, `elution_time`,
#'     `elution_volume`): Elution position
#'   - `value` (or `signal`, `response`, `intensity`, `ri`, `uv`): Detector
#'     response, with the baseline already corrected
#' @param known_mn Known number-average molecular weight (Mn) in Daltons.
#' @param known_mw Known weight-average molecular weight (Mw) in Daltons.
#' @param fit_type Type of calibration curve:
#'   - `"linear"` (default): log10(M) = C1 + C2*V (classic Hamielec)
#'   - `"quadratic"`: log10(M) = C1 + C2*V + C3*V^2. Requires
#'     `method = "integral"`
#' @param method Calibration method:
#'   - `"hamielec"` (default): Optimize to match Mn and Mw
#'   - `"integral"`: Use cumulative MWD matching (requires `reference_mwd`)
#' @param reference_mwd Optional data frame for integral method containing the
#'   known cumulative molecular weight distribution of the broad standard:
#'   - `mw`: Molecular weight values (Daltons)
#'   - `cumulative`: Cumulative weight fraction (0 to 1)
#'
#'   Required when `method = "integral"`. Can be obtained from the standard's
#'   certificate of analysis or determined by light scattering/viscometry.
#' @param integration_range Optional numeric vector `c(min, max)` specifying
#'   the elution range to use for the broad standard. If `NULL` (the default),
#'   uses the whole peak, down to the baseline noise. See **Range of the broad
#'   standard**.
#' @param extrapolation How to handle data outside the calibration range:
#'   - `"warn"` (default): Extrapolate but warn
#'   - `"none"`: Return NA for out-of-range values
#' @param output_col Name for the output molecular weight column.
#'   Default is `"mw"`. The step stops with an error if the data already
#'   have a column with this name.
#' @param log_output Logical. If `TRUE` (default), output column contains
#'   log10(MW). If `FALSE`, output contains MW in Daltons.
#' @param role Role for generated columns.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with the new step added.
#'
#' @details
#' This step implements broad standard calibration methods for SEC/GPC, which
#' use a single polydisperse standard with known molecular weight averages
#' instead of multiple narrow standards.
#'
#' **Hamielec Method:**
#'
#' Based on Balke, Hamielec, LeClair, and Pearce (1969). It assumes a linear
#' calibration relationship:
#'
#' \deqn{\log_{10}(M) = C_1 + C_2 \cdot V}
#'
#' The algorithm simultaneously optimizes coefficients C1 and C2 using
#' Nelder-Mead optimization to minimize the squared relative errors between
#' calculated and known Mn and Mw values. Both methods assume that molecular
#' weight falls as elution volume rises, so C2 is always negative.
#'
#' Two averages can fix two coefficients. A quadratic curve has three, so many
#' different curves would match Mn and Mw equally well, and this combination is
#' an error.
#'
#' **Integral/Cumulative Match Method:**
#'
#' The integral method matches the entire cumulative MWD shape rather than just
#' Mn and Mw. This requires a reference cumulative distribution (`reference_mwd`)
#' typically obtained from the standard's certificate or measured by light
#' scattering/viscometry. The algorithm optimizes calibration coefficients to
#' minimize the sum of squared differences between the calculated and reference
#' cumulative distributions.
#'
#' The integral method uses the supplied cumulative distribution, while the
#' Hamielec method matches Mn and Mw. Choose integral matching when a reference
#' distribution is available and appropriate for the standard. It is the only
#' method here that can fit a quadratic curve.
#'
#' **Range of the broad standard:**
#'
#' The known averages describe the whole polymer, so the range must hold all of
#' it. If the tails are cut off, the fitted line tilts to make up for them, and
#' the calculated Mn and Mw still match. By default the range is found as in
#' [step_sec_integration_window()].
#'
#' Correct the baseline of `broad_standard` first. Small offsets matter, because
#' they add area where molecular weight is highest and lowest. In simulated
#' standards with a dispersity of 2, an offset of 0.3% of the peak height put
#' molecular weights near the ends of the peak off by 25% to 90%. Longer traces
#' did worse. There is a warning when:
#'
#' - the baseline beside the peak is more than 0.15% of the peak height from zero
#' - the signal reaches the end of the trace
#' - there is more than one peak. Set `integration_range` to leave out a solvent
#'   or marker peak
#'
#' **When to Use Broad Standard Calibration:**
#'
#' - QC labs running the same polymer type repeatedly
#' - When narrow standards aren't available for your polymer
#' - When you have a well-characterized in-house reference material
#' - Produces molecular weights relative to the supplied reference standard
#'
#' **Limitations:**
#'
#' - Results are only valid for polymers with similar hydrodynamic behavior
#' - Linear calibration may not fit well over very wide MW ranges
#' - Requires well-characterized broad standard (accurate Mn and Mw)
#' - Integral method requires full cumulative MWD data
#'
#' @references
#' Balke, S.T., Hamielec, A.E., LeClair, B.P., and Pearce, S.L. (1969).
#' Gel permeation chromatography.
#' *Industrial & Engineering Chemistry Product Research and Development*,
#' 8(1), 54-57.
#'
#' @family sec-calibration
#' @export
#'
#' @examples
#' \dontrun{
#' library(recipes)
#' library(measure)
#'
#' data(sec_triple_detect)
#'
#' # Create broad standard chromatogram data
#' broad_std <- data.frame(
#'   time = seq(8, 22, by = 0.1),
#'   signal = dnorm(seq(8, 22, by = 0.1), mean = 15, sd = 1.5)
#' )
#'
#' # Apply broad standard calibration
#' rec <- recipe(~., data = sec_triple_detect) |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_baseline() |>
#'   step_sec_broad_standard(
#'     broad_standard = broad_std,
#'     known_mn = 50000,
#'     known_mw = 150000
#'   ) |>
#'   prep()
#'
#' # Check calibration results
#' tidy(rec, number = 3)
#' }
step_sec_broad_standard <- function(
  recipe,
  measures = NULL,
  broad_standard = NULL,
  known_mn = NULL,
  known_mw = NULL,
  fit_type = c("linear", "quadratic"),
  method = c("hamielec", "integral"),
  reference_mwd = NULL,
  integration_range = NULL,
  extrapolation = c("warn", "none"),
  output_col = "mw",
  log_output = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_broad_standard")
) {
  fit_type <- match.arg(fit_type)
  method <- match.arg(method)
  extrapolation <- match.arg(extrapolation)

  if (method == "hamielec" && fit_type == "quadratic") {
    cli::cli_abort(
      c(
        "{.code fit_type = \"quadratic\"} cannot be used with {.code method = \"hamielec\"}.",
        "x" = "Mn and Mw cannot determine three coefficients. Many curves match them equally well.",
        "i" = "Use {.code fit_type = \"linear\"}, or {.code method = \"integral\"} with a {.arg reference_mwd}."
      )
    )
  }

  # Validate required parameters
  if (is.null(broad_standard)) {
    cli::cli_abort(
      "{.arg broad_standard} is required for broad standard calibration."
    )
  }

  if (!is.data.frame(broad_standard)) {
    cli::cli_abort("{.arg broad_standard} must be a data frame.")
  }

  if (is.null(known_mn) || is.null(known_mw)) {
    cli::cli_abort("Both {.arg known_mn} and {.arg known_mw} are required.")
  }

  if (!is.numeric(known_mn) || known_mn <= 0) {
    cli::cli_abort("{.arg known_mn} must be a positive number.")
  }

  if (!is.numeric(known_mw) || known_mw <= 0) {
    cli::cli_abort("{.arg known_mw} must be a positive number.")
  }

  if (known_mw < known_mn) {
    cli::cli_abort(
      "{.arg known_mw} must be greater than or equal to {.arg known_mn}."
    )
  }

  # Validate broad standard has required columns
  .validate_broad_standard_columns(broad_standard)

  # Validate reference_mwd for integral method
  if (method == "integral") {
    if (is.null(reference_mwd)) {
      cli::cli_abort(
        c(
          "The {.val integral} method requires {.arg reference_mwd}.",
          "i" = "Provide a data frame with {.field mw} and {.field cumulative} columns.",
          "i" = "Use {.val hamielec} method if you only have Mn and Mw values."
        )
      )
    }

    if (!is.data.frame(reference_mwd)) {
      cli::cli_abort("{.arg reference_mwd} must be a data frame.")
    }

    if (!all(c("mw", "cumulative") %in% names(reference_mwd))) {
      cli::cli_abort(
        c(
          "{.arg reference_mwd} must contain {.field mw} and {.field cumulative} columns.",
          "i" = "{.field mw}: Molecular weight values in Daltons",
          "i" = "{.field cumulative}: Cumulative weight fraction (0 to 1)"
        )
      )
    }

    if (
      !is.numeric(reference_mwd$mw) || !is.numeric(reference_mwd$cumulative)
    ) {
      cli::cli_abort(
        "Columns {.field mw} and {.field cumulative} must be numeric."
      )
    }

    if (
      any(reference_mwd$cumulative < 0) || any(reference_mwd$cumulative > 1)
    ) {
      cli::cli_abort(
        "{.field cumulative} values must be between 0 and 1."
      )
    }

    if (nrow(reference_mwd) < 5) {
      cli::cli_abort(
        "{.arg reference_mwd} must have at least 5 data points."
      )
    }
  }

  recipes::add_step(
    recipe,
    step_sec_broad_standard_new(
      measures = measures,
      broad_standard = broad_standard,
      known_mn = known_mn,
      known_mw = known_mw,
      fit_type = fit_type,
      method = method,
      reference_mwd = reference_mwd,
      integration_range = integration_range,
      extrapolation = extrapolation,
      output_col = output_col,
      log_output = log_output,
      calibration_coefficients = NULL,
      calibration_range = NULL,
      calibration_diagnostics = NULL,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

#' Validate broad standard data frame has required columns
#' @noRd
.validate_broad_standard_columns <- function(broad_standard) {
  # Check for location column
  location_cols <- c(
    "location",
    "time",
    "volume",
    "retention",
    "elution_time",
    "elution_volume"
  )
  has_location <- any(names(broad_standard) %in% location_cols)

  if (!has_location) {
    cli::cli_abort(
      c(
        "Broad standard data frame must have a location column.",
        "i" = "Expected one of: {.val {location_cols}}"
      )
    )
  }

  # Check for signal column
  signal_cols <- c("value", "signal", "response", "intensity", "ri", "uv")
  has_signal <- any(names(broad_standard) %in% signal_cols)

  if (!has_signal) {
    cli::cli_abort(
      c(
        "Broad standard data frame must have a signal column.",
        "i" = "Expected one of: {.val {signal_cols}}"
      )
    )
  }

  invisible(TRUE)
}

#' Get location column from broad standard
#' @noRd
.get_broad_location_col <- function(broad_standard) {
  location_cols <- c(
    "location",
    "time",
    "volume",
    "retention",
    "elution_time",
    "elution_volume"
  )
  found <- names(broad_standard)[names(broad_standard) %in% location_cols]
  found[1]
}

#' Get signal column from broad standard
#' @noRd
.get_broad_signal_col <- function(broad_standard) {
  signal_cols <- c("value", "signal", "response", "intensity", "ri", "uv")
  found <- names(broad_standard)[names(broad_standard) %in% signal_cols]
  found[1]
}

step_sec_broad_standard_new <- function(
  measures,
  broad_standard,
  known_mn,
  known_mw,
  fit_type,
  method,
  reference_mwd,
  integration_range,
  extrapolation,
  output_col,
  log_output,
  calibration_coefficients,
  calibration_range,
  calibration_diagnostics,
  role,
  trained,
  skip,
  id
) {
  recipes::step(
    subclass = "sec_broad_standard",
    measures = measures,
    broad_standard = broad_standard,
    known_mn = known_mn,
    known_mw = known_mw,
    fit_type = fit_type,
    method = method,
    reference_mwd = reference_mwd,
    integration_range = integration_range,
    extrapolation = extrapolation,
    output_col = output_col,
    log_output = log_output,
    calibration_coefficients = calibration_coefficients,
    calibration_range = calibration_range,
    calibration_diagnostics = calibration_diagnostics,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' Calculate Mn and Mw for given calibration coefficients
#' @noRd
.calc_mw_from_coefficients <- function(
  location,
  signal,
  coefficients,
  fit_type
) {
  # Apply calibration to get log10(MW)
  if (fit_type == "linear") {
    log_mw <- coefficients[1] + coefficients[2] * location
  } else {
    # quadratic
    log_mw <- coefficients[1] +
      coefficients[2] * location +
      coefficients[3] * location^2
  }

  # Convert to MW
  mw <- 10^log_mw

  # Weight is proportional to signal (ensure non-negative)
  w <- pmax(signal, 0)

  # Only use positive weights
  valid <- w > 0 & is.finite(mw) & mw > 0
  if (sum(valid) < 2) {
    return(list(mn = NA_real_, mw = NA_real_, dispersity = NA_real_))
  }

  mw <- mw[valid]
  w <- w[valid]
  sum_w <- sum(w)

  # Calculate Mn and Mw
  mn <- sum_w / sum(w / mw)
  mw_calc <- sum(w * mw) / sum_w
  dispersity <- mw_calc / mn

  list(mn = mn, mw = mw_calc, dispersity = dispersity)
}

#' Starting values for a broad standard fit on an axis from -1 to 1
#'
#' A peak that is symmetric in volume gives the same Mn and Mw for a line that
#' rises and one that falls. Larger molecules elute first, so the fit works with
#' the logarithm of the slope's size, which cannot change sign.
#'
#' The start is the exact line for a log-normal polymer. Its ln(M) has variance
#' ln(Mw / Mn) and a mean halfway between ln(Mn) and ln(Mw).
#' @noRd
.broad_standard_start <- function(scaled, signal, known_mn, known_mw) {
  w <- pmax(signal, 0) / sum(pmax(signal, 0))
  center <- sum(w * scaled)
  spread <- sqrt(sum(w * (scaled - center)^2))
  # A dispersity of exactly 1 would give a flat line
  dispersity <- max(known_mw / known_mn, 1 + 1e-6)
  slope <- sqrt(log(dispersity)) / log(10) / spread
  unname(c(mean(log10(c(known_mn, known_mw))) + slope * center, log(slope)))
}

#' Turn fitted parameters into polynomial coefficients with a falling slope
#' @noRd
.falling_slope <- function(params) {
  params[2] <- -exp(params[2])
  params
}

#' Points of the broad standard to fit
#'
#' The known averages describe the whole polymer, so the default is the whole
#' detected peak. Leaving out its tails tilts the fitted line to compensate, and
#' the calculated averages still match. An uncorrected baseline does the same,
#' so signs of one give a warning.
#' @noRd
.broad_standard_points <- function(location, signal, integration_range) {
  finite <- is.finite(location) & is.finite(signal)
  if (!is.null(integration_range)) {
    return(which(
      finite &
        location >= integration_range[1] &
        location <= integration_range[2]
    ))
  }

  # Too few points for a fit, which the caller reports
  if (sum(finite) < 10) {
    return(which(finite))
  }

  span <- .sec_signal_span(location, signal)
  if (is.null(span)) {
    cli::cli_warn(c(
      "No peak rises above the noise in {.arg broad_standard}.",
      "i" = "The whole trace is used. Plot it, and set {.arg integration_range} if it holds a peak."
    ))
    return(which(finite))
  }

  # Signal at an end of the trace leaves no baseline there to check
  cut_off <- span$start <= min(location[finite]) ||
    span$end >= max(location[finite])
  level <- .baseline_beside_peak(location[finite], signal[finite], span)

  problem <- if (cut_off) {
    "The signal of {.arg broad_standard} reaches the end of its trace."
  } else if (abs(level) > 0.0015) {
    "The baseline beside the peak of {.arg broad_standard} is at {signif(100 * level, 2)}% of the highest signal instead of zero."
  } else if (span$populations > 1) {
    "{.arg broad_standard} has {span$populations} separate peaks, and all of them are used."
  }
  if (!is.null(problem)) {
    cli::cli_warn(
      c(
        problem,
        "x" = "The calibration can be far off even when Mn and Mw match, because they describe the whole polymer and nothing else.",
        "i" = "Correct the baseline, or set {.arg integration_range} to the limits of the polymer peak."
      ),
      class = "measure_sec_broad_standard_range"
    )
  }

  inside <- which(finite & location >= span$start & location <= span$end)
  # A sparsely sampled trace can have too few points inside the peak
  if (length(inside) > 10) inside else which(finite)
}

#' Baseline level beside a detected peak, as a fraction of the highest signal
#'
#' Each side has its own level, so that a slope shows. The median leaves out
#' small peaks. Returns the level furthest from zero.
#' @noRd
.baseline_beside_peak <- function(location, signal, span) {
  sides <- list(location < span$start, location > span$end)
  levels <- vapply(
    sides,
    function(side) if (sum(side) < 10) 0 else stats::median(signal[side]),
    numeric(1)
  )
  levels[which.max(abs(levels))] / max(signal)
}

#' Objective function for Hamielec optimization
#' @noRd
.hamielec_objective <- function(
  params,
  location,
  signal,
  known_mn,
  known_mw
) {
  params <- .falling_slope(params)
  result <- .calc_mw_from_coefficients(location, signal, params, "linear")

  if (is.na(result$mn) || is.na(result$mw)) {
    return(1e10)
  }

  # Objective: minimize squared relative errors in Mn and Mw
  err_mn <- ((result$mn - known_mn) / known_mn)^2
  err_mw <- ((result$mw - known_mw) / known_mw)^2

  err_mn + err_mw
}

#' Fit a linear Hamielec calibration
#' @noRd
.fit_hamielec <- function(
  location,
  signal,
  known_mn,
  known_mw,
  integration_range
) {
  idx <- .broad_standard_points(location, signal, integration_range)
  location <- location[idx]
  signal <- signal[idx]

  if (length(location) < 10) {
    cli::cli_abort("Insufficient data points in broad standard chromatogram.")
  }

  known_dispersity <- known_mw / known_mn

  # Fit on an axis scaled to -1..1, as in .fit_integral()
  v_mid <- mean(range(location))
  v_half <- diff(range(location)) / 2
  scaled <- (location - v_mid) / v_half

  result <- stats::optim(
    par = .broad_standard_start(scaled, signal, known_mn, known_mw),
    fn = .hamielec_objective,
    location = scaled,
    signal = signal,
    known_mn = known_mn,
    known_mw = known_mw,
    method = "Nelder-Mead",
    control = list(maxit = 1000)
  )

  coefficients <- .unscale_coefficients(
    .falling_slope(result$par),
    v_mid,
    v_half
  )

  # Calculate final MW values with fitted coefficients
  final_result <- .calc_mw_from_coefficients(
    location,
    signal,
    coefficients,
    "linear"
  )

  # Calculate diagnostics
  mn_error_pct <- 100 * (final_result$mn - known_mn) / known_mn
  mw_error_pct <- 100 * (final_result$mw - known_mw) / known_mw
  dispersity_error_pct <- 100 *
    (final_result$dispersity - known_dispersity) /
    known_dispersity

  diagnostics <- list(
    known_mn = known_mn,
    known_mw = known_mw,
    known_dispersity = known_dispersity,
    calculated_mn = final_result$mn,
    calculated_mw = final_result$mw,
    calculated_dispersity = final_result$dispersity,
    mn_error_pct = mn_error_pct,
    mw_error_pct = mw_error_pct,
    dispersity_error_pct = dispersity_error_pct,
    convergence = result$convergence,
    iterations = result$counts["function"],
    final_objective = result$value
  )

  # Warn if fit is poor
  if (abs(mn_error_pct) > 5 || abs(mw_error_pct) > 5) {
    cli::cli_warn(
      c(
        "Broad standard calibration fit has >5% error.",
        "i" = "Mn error: {round(mn_error_pct, 2)}%, Mw error: {round(mw_error_pct, 2)}%",
        "i" = "Consider adjusting integration range or using different fit type."
      )
    )
  }

  list(
    coefficients = coefficients,
    calibration_range = range(location),
    diagnostics = diagnostics
  )
}

#' Objective function for integral/cumulative match optimization
#' @noRd
.integral_objective <- function(
  params,
  location,
  signal,
  reference_mwd,
  fit_type
) {
  params <- .falling_slope(params)

  # Apply calibration to get log10(MW)
  if (fit_type == "linear") {
    log_mw <- params[1] + params[2] * location
  } else {
    # quadratic
    log_mw <- params[1] + params[2] * location + params[3] * location^2
  }

  # Convert to MW
  mw <- 10^log_mw

  # Weight is proportional to signal (ensure non-negative)
  w <- pmax(signal, 0)

  # Only use valid points

  valid <- w > 0 & is.finite(mw) & mw > 0
  if (sum(valid) < 5) {
    return(1e10)
  }

  mw <- mw[valid]
  w <- w[valid]

  # Sort by MW (ascending) for cumulative calculation
  ord <- order(mw)
  mw_sorted <- mw[ord]
  w_sorted <- w[ord]

  # Cumulative weight fraction at each slice's own molecular weight, which has
  # half of that slice below it
  cum_frac <- (cumsum(w_sorted) - w_sorted / 2) / sum(w_sorted)

  # Interpolate reference cumulative at calculated MW values
  # Use log-scale for interpolation (MW values span orders of magnitude)
  ref_cum_interp <- stats::approx(
    x = log10(reference_mwd$mw),
    y = reference_mwd$cumulative,
    xout = log10(mw_sorted),
    rule = 2 # Extrapolate using boundary values
  )$y

  # Sum of squared differences between calculated and reference cumulative
  sum((cum_frac - ref_cum_interp)^2)
}

#' Convert polynomial coefficients from (V - center) / half_width back to V
#' @noRd
.unscale_coefficients <- function(params, center, half_width) {
  slope <- params[2] / half_width
  if (length(params) == 2) {
    return(c(intercept = params[1] - slope * center, slope = slope))
  }
  quadratic <- params[3] / half_width^2
  c(
    intercept = params[1] - slope * center + quadratic * center^2,
    slope = slope - 2 * quadratic * center,
    quadratic = quadratic
  )
}

#' Fit integral/cumulative match calibration
#' @noRd
.fit_integral <- function(
  location,
  signal,
  reference_mwd,
  known_mn,
  known_mw,
  fit_type,
  integration_range
) {
  idx <- .broad_standard_points(location, signal, integration_range)
  location <- location[idx]
  signal <- signal[idx]

  if (length(location) < 10) {
    cli::cli_abort("Insufficient data points in broad standard chromatogram.")
  }

  # Sort reference MWD by MW
  ref_ord <- order(reference_mwd$mw)
  reference_mwd <- reference_mwd[ref_ord, ]

  known_dispersity <- known_mw / known_mn

  # Fit on an axis scaled to -1..1. On the elution axis itself the coefficients
  # are so strongly coupled that Nelder-Mead can stop far from the best curve.
  v_mid <- mean(range(location))
  v_half <- diff(range(location)) / 2
  scaled <- (location - v_mid) / v_half

  initial_params <- .broad_standard_start(scaled, signal, known_mn, known_mw)
  if (fit_type == "quadratic") {
    initial_params <- c(initial_params, 0)
  }

  result <- stats::optim(
    par = initial_params,
    fn = .integral_objective,
    location = scaled,
    signal = signal,
    reference_mwd = reference_mwd,
    fit_type = fit_type,
    method = "Nelder-Mead",
    control = list(maxit = 2000)
  )

  coefficients <- .unscale_coefficients(
    .falling_slope(result$par),
    v_mid,
    v_half
  )

  # Calculate final MW values with fitted coefficients
  final_result <- .calc_mw_from_coefficients(
    location,
    signal,
    coefficients,
    fit_type
  )

  # Calculate diagnostics
  mn_error_pct <- 100 * (final_result$mn - known_mn) / known_mn
  mw_error_pct <- 100 * (final_result$mw - known_mw) / known_mw
  dispersity_error_pct <- 100 *
    (final_result$dispersity - known_dispersity) /
    known_dispersity

  diagnostics <- list(
    known_mn = known_mn,
    known_mw = known_mw,
    known_dispersity = known_dispersity,
    calculated_mn = final_result$mn,
    calculated_mw = final_result$mw,
    calculated_dispersity = final_result$dispersity,
    mn_error_pct = mn_error_pct,
    mw_error_pct = mw_error_pct,
    dispersity_error_pct = dispersity_error_pct,
    convergence = result$convergence,
    iterations = result$counts["function"],
    final_objective = result$value,
    method = "integral"
  )

  # Warn if fit results in poor Mn/Mw match
  # (integral method prioritizes shape, so Mn/Mw may differ slightly)
  if (abs(mn_error_pct) > 10 || abs(mw_error_pct) > 10) {
    cli::cli_warn(
      c(
        "Integral calibration has >10% deviation from known Mn/Mw.",
        "i" = "Mn error: {round(mn_error_pct, 2)}%, Mw error: {round(mw_error_pct, 2)}%",
        "i" = "This may indicate the reference MWD shape doesn't match the chromatogram."
      )
    )
  }

  list(
    coefficients = coefficients,
    calibration_range = range(location),
    diagnostics = diagnostics
  )
}

#' @export
prep.step_sec_broad_standard <- function(x, training, info = NULL, ...) {
  check_for_measure(training)
  .sec_check_output_collision(c(output_col = x$output_col), training)

  # Find measure columns if not specified
  if (is.null(x$measures)) {
    measures <- find_measure_cols(training)
  } else {
    measures <- x$measures
  }

  # Extract broad standard data
  broad_standard <- x$broad_standard
  location_col <- .get_broad_location_col(broad_standard)
  signal_col <- .get_broad_signal_col(broad_standard)

  location <- broad_standard[[location_col]]
  signal <- broad_standard[[signal_col]]

  # Fit calibration based on method
  if (x$method == "integral") {
    fit_result <- .fit_integral(
      location = location,
      signal = signal,
      reference_mwd = x$reference_mwd,
      known_mn = x$known_mn,
      known_mw = x$known_mw,
      fit_type = x$fit_type,
      integration_range = x$integration_range
    )
  } else {
    # Default to Hamielec method
    fit_result <- .fit_hamielec(
      location = location,
      signal = signal,
      known_mn = x$known_mn,
      known_mw = x$known_mw,
      integration_range = x$integration_range
    )
  }

  step_sec_broad_standard_new(
    measures = measures,
    broad_standard = x$broad_standard,
    known_mn = x$known_mn,
    known_mw = x$known_mw,
    fit_type = x$fit_type,
    method = x$method,
    reference_mwd = x$reference_mwd,
    integration_range = x$integration_range,
    extrapolation = x$extrapolation,
    output_col = x$output_col,
    log_output = x$log_output,
    calibration_coefficients = fit_result$coefficients,
    calibration_range = fit_result$calibration_range,
    calibration_diagnostics = fit_result$diagnostics,
    role = x$role,
    trained = TRUE,
    skip = x$skip,
    id = x$id
  )
}

#' @export
bake.step_sec_broad_standard <- function(object, new_data, ...) {
  coefficients <- object$calibration_coefficients
  calibration_range <- object$calibration_range
  extrapolation <- object$extrapolation
  output_col <- object$output_col
  log_output <- object$log_output
  fit_type <- object$fit_type
  measures <- object$measures

  # Use first measure column for location data
  col <- measures[1]

  mw_list <- purrr::map(new_data[[col]], function(m) {
    location <- m$location

    # Check for out-of-range values
    out_of_range <- location < calibration_range[1] |
      location > calibration_range[2]

    if (any(out_of_range) && extrapolation == "warn") {
      n_out <- sum(out_of_range)
      pct_out <- round(100 * n_out / length(location), 1)
      cli::cli_warn(
        c(
          "{n_out} points ({pct_out}%) are outside calibration range.",
          "i" = "Calibration range: {round(calibration_range[1], 2)} to {round(calibration_range[2], 2)}"
        )
      )
    }

    # Apply calibration to get log10(MW)
    if (fit_type == "linear") {
      log_mw <- coefficients["intercept"] + coefficients["slope"] * location
    } else {
      log_mw <- coefficients["intercept"] +
        coefficients["slope"] * location +
        coefficients["quadratic"] * location^2
    }

    # Handle out-of-range based on extrapolation setting
    if (extrapolation == "none") {
      log_mw[out_of_range] <- NA_real_
    }

    # Apply reasonable bounds
    log_mw[log_mw < 1] <- NA_real_ # < 10 Da
    log_mw[log_mw > 10] <- NA_real_ # > 10^10 Da

    # Convert to MW if requested
    if (log_output) {
      value <- as.numeric(log_mw)
    } else {
      value <- 10^log_mw
    }

    new_measure_tbl(location = location, value = value)
  })

  new_data[[output_col]] <- new_measure_list(mw_list)

  tibble::as_tibble(new_data)
}

#' @export
print.step_sec_broad_standard <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  title <- sprintf(
    "SEC broad standard calibration (%s, %s)",
    x$method,
    x$fit_type
  )

  if (x$trained && !is.null(x$calibration_diagnostics)) {
    diag <- x$calibration_diagnostics
    title <- sprintf(
      "%s, Mn err=%.1f%%, Mw err=%.1f%%",
      title,
      diag$mn_error_pct,
      diag$mw_error_pct
    )
  }

  if (x$trained) {
    cat(title, " -> ", x$output_col, sep = "")
  } else {
    cat(title)
  }

  cat("\n")
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_broad_standard <- function(x, ...) {
  if (x$trained && !is.null(x$calibration_diagnostics)) {
    diag <- x$calibration_diagnostics
    tibble::tibble(
      method = x$method,
      fit_type = x$fit_type,
      known_mn = diag$known_mn,
      known_mw = diag$known_mw,
      known_dispersity = diag$known_dispersity,
      calculated_mn = diag$calculated_mn,
      calculated_mw = diag$calculated_mw,
      calculated_dispersity = diag$calculated_dispersity,
      mn_error_pct = diag$mn_error_pct,
      mw_error_pct = diag$mw_error_pct,
      dispersity_error_pct = diag$dispersity_error_pct,
      calibration_min = x$calibration_range[1],
      calibration_max = x$calibration_range[2],
      coefficients = list(x$calibration_coefficients),
      convergence = diag$convergence,
      output_col = x$output_col,
      id = x$id
    )
  } else {
    tibble::tibble(
      method = x$method,
      fit_type = x$fit_type,
      known_mn = x$known_mn,
      known_mw = x$known_mw,
      known_dispersity = if (!is.null(x$known_mw) && !is.null(x$known_mn)) {
        x$known_mw / x$known_mn
      } else {
        NA_real_
      },
      calculated_mn = NA_real_,
      calculated_mw = NA_real_,
      calculated_dispersity = NA_real_,
      mn_error_pct = NA_real_,
      mw_error_pct = NA_real_,
      dispersity_error_pct = NA_real_,
      calibration_min = NA_real_,
      calibration_max = NA_real_,
      coefficients = list(NULL),
      convergence = NA_integer_,
      output_col = x$output_col,
      id = x$id
    )
  }
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_broad_standard <- function(x, ...) {
  c("measure.sec", "measure")
}
