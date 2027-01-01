# ==============================================================================
# step_sec_mw_averages
#
# Calculate molecular weight averages (Mn, Mw, Mz, Mp, dispersity)
# ==============================================================================

#' Calculate Molecular Weight Averages for SEC/GPC
#'
#' `step_sec_mw_averages()` creates a *specification* of a recipe step that
#' calculates molecular weight averages from size exclusion chromatography data.
#'
#' @param recipe A recipe object.
#' @param measures An optional character vector of measure column names.
#' @param calibration Calibration method for converting x-axis to log(MW).
#'   Can be:
#'   - `NULL` (default): Assumes x-axis is already log10(MW)
#'   - A numeric vector of length 2: Linear calibration `c(slope, intercept)`
#'     where `log10(MW) = slope * x + intercept`
#'   - `"auto"`: Estimate from data range (assumes typical polymer range)
#' @param mw_col Optional name of a measure column containing molecular weight
#'   at each concentration slice. A curve created by
#'   [step_sec_conventional_cal()] for the selected signal is used automatically
#'   when it is unambiguous. Do not combine this with `calibration`.
#' @param mw_scale Scale of `mw_col`: `"log10"` or `"absolute"` (g/mol).
#'   Required for a manually supplied curve; inferred for a tagged calibration
#'   curve. When no MW curve or calibration is supplied, the signal location is
#'   interpreted as log10(MW) for backwards compatibility.
#' @param integration_range Optional numeric vector `c(min, max)` specifying
#'   the x-axis range for integration. If `NULL`, uses a row-specific
#'   `.integration_window` when present, otherwise the full measured range.
#' @param output_cols Character vector of metrics to calculate. Default
#'   includes all: `c("mn", "mw", "mz", "mp", "dispersity")`.
#' @param include_budget With `include_uncertainty = TRUE`, keep unrounded
#'   standard uncertainties and add a prefixed `uncertainty_budget` list column.
#'   Each absolute-detector budget reports relative Mw contributions and
#'   whether systematic sensitivities cancel in dispersity. A composite source
#'   has no single sensitivity. Rows without absolute propagation contain NULL.
#' @param include_uncertainty Logical. If `TRUE`, adds the standard uncertainty
#'   of Mn, Mw, Mz and dispersity. Default is `FALSE`.
#' @param calibration_error Standard deviation of one calibration standard in
#'   log10(MW) units. Optional when the molecular-weight curve comes from
#'   [step_sec_conventional_cal()], which supplies the residual standard error of
#'   its fit. Set it to use a known value instead, such as the certified
#'   uncertainty of the standards.
#' @param prefix Prefix for output column names. Default is `"mw_"`.
#' @param role Role for generated columns. Default is `"predictor"`.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with the new step added.
#'
#' @details
#' This step calculates standard molecular weight averages from SEC/GPC data:
#'
#' | Metric | Formula | Description |
#' |--------|---------|-------------|
#' | Mn | sum(w) / sum(w/M) | Number-average molecular weight |
#' | Mw | sum(wM) / sum(w) | Weight-average molecular weight |
#' | Mz | sum(wM^2) / sum(wM) | Z-average molecular weight |
#' | Mp | M at peak maximum | Peak molecular weight |
#' | D | Mw/Mn | Dispersity (polydispersity index) |
#'
#' The detector signal is assumed to be proportional to weight concentration.
#' For RI detection, this is typically valid. For UV detection, response factors
#' may need to be applied first. Slice weights use trapezoidal integration on
#' the original elution axis, including for unevenly spaced data. When
#' `.excluded_regions` is present, regions marked `integration` or `both` are
#' removed and each retained interval is integrated separately; baseline-only
#' exclusions do not affect these calculations. Explicit `integration_range`
#' values override row-specific `.integration_window` metadata. A positive
#' signal without a valid molecular weight is an error, rather than silently
#' discarded. `calibration = "auto"` generates an illustrative synthetic axis,
#' not an experimental calibration.
#'
#' **Checks on the integrated signal:**
#'
#' The step warns when more than 1% of the area, or 5% of the Mz numerator
#' `sum(w * M^2)`, comes from outside the elution range of the calibration
#' standards. It gives a similar warning when no integration range was set and
#' baseline outside the detected peak contributes that much.
#'
#' **Uncertainty:**
#'
#' With `include_uncertainty = TRUE` the step reports standard uncertainties
#' (one standard deviation) from two sources:
#'
#' - The calibration fit or absolute detector model. Only an error that scales
#'   Mn and Mw equally cancels in dispersity. Sensitivities can vary by slice.
#' - White detector noise, estimated from the trace. Smoothing before this step
#'   makes the estimate too small.
#'
#' For a 95% interval from a fit with few standards, multiply by
#' `qt(0.975, df)`, where `df` is the residual degrees of freedom of the fit.
#'
#' The estimate leaves out baseline placement, integration limits, band
#' broadening, flow-rate changes, sample preparation, and any mismatch between
#' the polymer and the standards. If no calibration fit is available,
#' `calibration_error` is applied as a shift common to all slices. Such a shift
#' says nothing about dispersity, so that uncertainty is `NA`.
#'
#' **Prerequisites:**
#' - Data should be baseline corrected
#' - X-axis should represent retention time/volume or log(MW)
#' - Integration limits should exclude solvent peaks
#'
#' @family sec-chromatography
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # One polystyrene sample
#' run <- subset(sec_triple_detect, sample_id == "PS-100K")
#' standards <- data.frame(
#'   retention = sec_ps_standards$retention_time,
#'   log_mw = sec_ps_standards$log_mp
#' )
#'
#' # Baseline, integration limits and a molecular weight for each reading
#' calibrated <- recipe(ri_signal + elution_time ~ sample_id, data = run) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_baseline(measures = "ri") |>
#'   step_sec_integration_window(measures = "ri") |>
#'   step_sec_conventional_cal(standards = standards, extrapolation = "none")
#'
#' calibrated |>
#'   step_sec_mw_averages() |>
#'   prep() |>
#'   bake(new_data = NULL) |>
#'   dplyr::select(sample_id, dplyr::starts_with("mw_"))
#'
#' # With standard uncertainties from the calibration fit and detector noise
#' calibrated |>
#'   step_sec_mw_averages(
#'     include_uncertainty = TRUE,
#'     calibration_error = 0.02 # RMSE in log10(MW)
#'   ) |>
#'   prep() |>
#'   bake(new_data = NULL) |>
#'   dplyr::select(sample_id, dplyr::starts_with("mw_"))
step_sec_mw_averages <- function(
  recipe,
  measures = NULL,
  calibration = NULL,
  integration_range = NULL,
  output_cols = c("mn", "mw", "mz", "mp", "dispersity"),
  include_uncertainty = FALSE,
  calibration_error = NULL,
  prefix = "mw_",
  role = "predictor",
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_mw_averages"),
  mw_col = NULL,
  mw_scale = NULL,
  include_budget = FALSE
) {
  if (
    !is.logical(include_budget) ||
      length(include_budget) != 1L ||
      is.na(include_budget) ||
      (include_budget && !isTRUE(include_uncertainty))
  ) {
    cli::cli_abort(
      "Set {.arg include_budget} to TRUE only with {.arg include_uncertainty} enabled."
    )
  }
  valid_cols <- c("mn", "mw", "mz", "mp", "dispersity")
  if (!all(output_cols %in% valid_cols)) {
    invalid <- setdiff(output_cols, valid_cols)
    cli::cli_abort(
      "Invalid output columns: {.val {invalid}}. Must be one of: {.val {valid_cols}}"
    )
  }

  if (!is.null(integration_range)) {
    .sec_validate_integration_range(integration_range)
  }

  if (!is.null(calibration_error)) {
    if (!is.numeric(calibration_error) || length(calibration_error) != 1) {
      cli::cli_abort(
        "{.arg calibration_error} must be a single numeric value (RMSE in log10 MW units)."
      )
    }
    if (calibration_error <= 0) {
      cli::cli_abort(
        "{.arg calibration_error} must be positive."
      )
    }
  }

  recipes::add_step(
    recipe,
    step_sec_mw_averages_new(
      measures = measures,
      calibration = calibration,
      integration_range = integration_range,
      output_cols = output_cols,
      include_uncertainty = include_uncertainty,
      include_budget = include_budget,
      calibration_error = calibration_error,
      mw_col = mw_col,
      mw_scale = mw_scale,
      prefix = prefix,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_mw_averages_new <- function(
  measures,
  calibration,
  integration_range,
  output_cols,
  include_uncertainty,
  include_budget,
  calibration_error,
  mw_col,
  mw_scale,
  prefix,
  role,
  trained,
  skip,
  id
) {
  recipes::step(
    subclass = "sec_mw_averages",
    measures = measures,
    calibration = calibration,
    integration_range = integration_range,
    output_cols = output_cols,
    include_uncertainty = include_uncertainty,
    include_budget = include_budget,
    calibration_error = calibration_error,
    mw_col = mw_col,
    mw_scale = mw_scale,
    prefix = prefix,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' @export
prep.step_sec_mw_averages <- function(x, training, info = NULL, ...) {
  check_for_measure(training)

  resolved <- .sec_resolve_mw_input(
    training,
    x$measures,
    x$mw_col,
    x$mw_scale,
    x$calibration
  )

  if (x$include_uncertainty && is.null(x$calibration_error)) {
    model <- if (!is.null(resolved$mw_col)) {
      .sec_mw_curve_calibration(training[[resolved$mw_col]])
    }
    if (is.null(model$covariance) && is.null(model$absolute_uncertainty)) {
      cli::cli_abort(c(
        "{.arg calibration_error} is required because no calibration fit with residual degrees of freedom is available.",
        "i" = "Add {.fn step_sec_conventional_cal} with more standards than coefficients, supply detector uncertainty on {.fn step_sec_mals}/{.fn step_sec_triple_detection}, or give the standard error of one standard in log10(MW)."
      ))
    }
  }

  step_sec_mw_averages_new(
    measures = resolved$measures,
    calibration = x$calibration,
    integration_range = x$integration_range,
    output_cols = x$output_cols,
    include_uncertainty = x$include_uncertainty,
    include_budget = isTRUE(x$include_budget),
    calibration_error = x$calibration_error,
    mw_col = resolved$mw_col,
    mw_scale = resolved$mw_scale,
    prefix = x$prefix,
    role = x$role,
    trained = TRUE,
    skip = x$skip,
    id = x$id
  )
}

#' Calculate MW averages from a single chromatogram
#' @noRd
.calc_mw_averages <- function(
  location,
  value,
  calibration,
  integration_range,
  output_cols,
  include_uncertainty = FALSE,
  calibration_error = NULL,
  mw_measure = NULL,
  mw_scale = NULL,
  excluded_regions = NULL,
  calibration_model = NULL,
  row_index = 1L,
  include_budget = FALSE
) {
  # Build full list of output column names (including uncertainties if requested)
  all_output_cols <- output_cols
  if (include_uncertainty) {
    all_output_cols <- c(
      output_cols,
      "mn_uncertainty",
      "mw_uncertainty",
      "mz_uncertainty",
      "dispersity_uncertainty"
    )
  }

  slices <- .sec_mw_slices(
    signal = list(location = location, value = value),
    mw_curve = mw_measure,
    mw_scale = mw_scale,
    calibration = calibration,
    integration_range = integration_range,
    excluded_regions = excluded_regions
  )
  if (length(slices$location) < 2) {
    result <- stats::setNames(
      rep(NA_real_, length(all_output_cols)),
      all_output_cols
    )
    return(result)
  }

  mw <- slices$mw
  w <- slices$weight

  # Remove zero weights
  valid <- w > 0 & is.finite(mw) & mw > 0
  if (sum(valid) < 2) {
    result <- stats::setNames(
      rep(NA_real_, length(all_output_cols)),
      all_output_cols
    )
    return(result)
  }

  mw <- mw[valid]
  w <- w[valid]

  result <- numeric(length(output_cols))
  names(result) <- output_cols

  # Calculate moments
  sum_w <- sum(w)

  if ("mn" %in% output_cols) {
    # Mn = sum(w) / sum(w/M)
    result["mn"] <- sum_w / sum(w / mw)
  }

  if ("mw" %in% output_cols) {
    # Mw = sum(wM) / sum(w)
    result["mw"] <- sum(w * mw) / sum_w
  }

  if ("mz" %in% output_cols) {
    # Mz = sum(wM^2) / sum(wM)
    result["mz"] <- sum(w * mw^2) / sum(w * mw)
  }

  if ("mp" %in% output_cols) {
    # Mp = MW at peak maximum
    peak_idx <- which.max(slices$signal[valid])
    result["mp"] <- mw[peak_idx]
  }

  if ("dispersity" %in% output_cols) {
    # D = Mw / Mn
    if ("mw" %in% names(result) && "mn" %in% names(result)) {
      result["dispersity"] <- result["mw"] / result["mn"]
    } else {
      mw_val <- sum(w * mw) / sum_w
      mn_val <- sum_w / sum(w / mw)
      result["dispersity"] <- mw_val / mn_val
    }
  }

  if (include_uncertainty) {
    uncertainty <- .sec_mw_uncertainty(
      slices,
      readings = location,
      noise = .sec_effective_noise(
        value[.sec_outside_regions(location, excluded_regions)]
      ),
      model = calibration_model,
      calibration_error = calibration_error,
      reading_mw = if (identical(mw_scale, "absolute")) mw_measure$value,
      reading_signal = value,
      row_index = row_index,
      include_budget = include_budget
    )
    if (include_budget) {
      result[names(uncertainty)] <- uncertainty
      attr(result, "budget") <- attr(uncertainty, "budget")
    } else {
      result[names(uncertainty)] <- signif(uncertainty, 2)
    }
  }

  result
}

#' @export
bake.step_sec_mw_averages <- function(object, new_data, ...) {
  calibration <- object$calibration
  integration_range <- object$integration_range
  output_cols <- object$output_cols
  include_uncertainty <- object$include_uncertainty
  calibration_error <- object$calibration_error
  prefix <- object$prefix

  # Calculate MW averages for each sample
  mw_curves <- if (is.null(object$mw_col)) {
    rep(list(NULL), nrow(new_data))
  } else {
    new_data[[object$mw_col]]
  }
  calibration_model <- if (!is.null(object$mw_col)) {
    .sec_mw_curve_calibration(new_data[[object$mw_col]])
  }
  if (
    include_uncertainty &&
      is.null(calibration_error) &&
      is.null(calibration_model$covariance) &&
      is.null(calibration_model$absolute_uncertainty)
  ) {
    cli::cli_abort(
      "The molecular-weight curve no longer carries its calibration fit; set {.arg calibration_error}."
    )
  }
  all_results <- purrr::map(seq_len(nrow(new_data)), function(i) {
    m <- new_data[[object$measures[1]]][[i]]
    metadata <- .sec_row_integration_metadata(
      new_data,
      i,
      integration_range = integration_range
    )
    .calc_mw_averages(
      m$location,
      m$value,
      calibration,
      metadata$integration_range,
      output_cols,
      include_uncertainty = include_uncertainty,
      calibration_error = calibration_error,
      mw_measure = mw_curves[[i]],
      mw_scale = object$mw_scale,
      excluded_regions = metadata$excluded_regions,
      calibration_model = calibration_model,
      row_index = i,
      include_budget = isTRUE(object$include_budget)
    )
  })

  .sec_warn_unsupported_mass(
    new_data,
    object,
    mw_curves = mw_curves,
    calibration_range = calibration_model$range
  )

  # Convert to data frame
  result_df <- do.call(rbind, all_results)
  result_df <- tibble::as_tibble(result_df)

  if (isTRUE(object$include_budget)) {
    result_df$uncertainty_budget <- lapply(all_results, attr, "budget")
  }

  # Add prefix to column names
  names(result_df) <- paste0(prefix, names(result_df))

  # Bind to original data
  new_data <- dplyr::bind_cols(new_data, result_df)

  tibble::as_tibble(new_data)
}

#' Warn when averages rest on extrapolated or signal-free slices
#'
#' Mw and Mz weight each slice by its molecular weight, so a small area beyond
#' the largest standard can dominate them. The share is reported for the area
#' and for the Mz numerator, sum(w * M^2).
#' @noRd
.sec_warn_unsupported_mass <- function(
  new_data,
  object,
  mw_curves,
  calibration_range
) {
  shares <- lapply(seq_len(nrow(new_data)), function(i) {
    signal <- new_data[[object$measures[1]]][[i]]
    metadata <- .sec_row_integration_metadata(
      new_data,
      i,
      integration_range = object$integration_range
    )
    slices <- suppressWarnings(.sec_mw_slices(
      signal = signal,
      mw_curve = mw_curves[[i]],
      mw_scale = object$mw_scale,
      calibration = object$calibration,
      integration_range = metadata$integration_range,
      excluded_regions = metadata$excluded_regions
    ))
    use <- slices$weight > 0
    weight <- slices$weight[use]
    third <- weight * slices$mw[use]^2
    share_outside <- function(limits) {
      outside <- slices$location[use] < limits[1] |
        slices$location[use] > limits[2]
      c(
        area = sum(weight[outside]) / sum(weight),
        mz = sum(third[outside]) / sum(third)
      )
    }
    none <- c(area = 0, mz = 0)
    if (length(weight) < 2) {
      return(list(extrapolated = none, baseline = none))
    }

    baseline <- none
    if (is.null(metadata$integration_range)) {
      span <- .sec_signal_span(
        signal$location,
        signal$value,
        excluded = metadata$excluded_regions
      )
      # Without a detectable peak the whole integral is baseline.
      baseline <- if (is.null(span)) {
        c(area = 1, mz = 1)
      } else {
        share_outside(c(span$start, span$end))
      }
    }
    list(
      extrapolated = if (is.null(calibration_range)) {
        none
      } else {
        share_outside(calibration_range)
      },
      baseline = baseline
    )
  })

  worst <- function(kind) {
    values <- vapply(shares, function(x) x[[kind]], numeric(2))
    values <- matrix(values, nrow = 2)
    list(
      count = sum(values[1, ] > 0.01 | values[2, ] > 0.05),
      area = signif(100 * max(values[1, ]), 2),
      mz = signif(100 * max(values[2, ]), 2)
    )
  }
  if (length(shares) == 0) {
    return(invisible(NULL))
  }

  extrapolated <- worst("extrapolated")
  if (extrapolated$count > 0) {
    cli::cli_warn(
      c(
        "Averages for {extrapolated$count} chromatogram{?s} depend on molecular weights outside the calibration standards.",
        "x" = "Up to {extrapolated$area}% of the area and {extrapolated$mz}% of the Mz numerator is extrapolated.",
        "i" = "Add standards that bracket the sample, or narrow the integration range."
      ),
      class = "measure_sec_extrapolated_mass"
    )
  }
  baseline <- worst("baseline")
  if (baseline$count > 0) {
    cli::cli_warn(
      c(
        "Averages for {baseline$count} chromatogram{?s} include baseline outside the detected peak.",
        "x" = "It supplies up to {baseline$area}% of the area and {baseline$mz}% of the Mz numerator.",
        "i" = "Add {.fn step_sec_integration_window} before this step, or set {.arg integration_range}."
      ),
      class = "measure_sec_baseline_mass"
    )
  }
  invisible(NULL)
}

#' @export
print.step_sec_mw_averages <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  cols <- paste(x$output_cols, collapse = ", ")
  title <- paste0("SEC MW averages (", cols, ")")
  if (x$include_uncertainty) {
    title <- paste0(title, " + uncertainties")
  }
  if (x$trained) {
    cat(title, " on <internal measurements>", sep = "")
  } else {
    cat(title)
  }
  cat("\n")
  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_mw_averages <- function(x, ...) {
  tibble::tibble(
    output_cols = list(x$output_cols),
    include_uncertainty = x$include_uncertainty,
    calibration_error = x$calibration_error %||% NA_real_,
    mw_col = x$mw_col %||% NA_character_,
    mw_scale = x$mw_scale %||% NA_character_,
    prefix = x$prefix,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_mw_averages <- function(x, ...) {
  c("measure.sec", "measure")
}
