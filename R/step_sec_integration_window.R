# ==============================================================================
# step_sec_integration_window
#
# Define integration window for MW calculations
# ==============================================================================

#' SEC/GPC Integration Window
#'
#' `step_sec_integration_window()` creates a *specification* of a recipe step
#' that defines the integration window (start and end x-axis bounds) for
#' molecular weight calculations. This step adds an `.integration_window`
#' column that downstream steps like [step_sec_mw_averages()] can use.
#'
#' @param recipe A recipe object. The step will be added to the sequence of
#'   operations for this recipe.
#' @param measures An optional character vector of measure column names to
#'   process. If `NULL` (the default), all measure columns are used except
#'   molecular-weight curves from a calibration or light-scattering step.
#' @param start Numeric. Start of integration window (x-axis value, e.g., mL).
#'   If `NULL` and `auto_detect = TRUE`, determined automatically from data.
#' @param end Numeric. End of integration window (x-axis value, e.g., mL).
#'   If `NULL` and `auto_detect = TRUE`, determined automatically from data.
#' @param auto_detect Logical. If `TRUE` (default), automatically determine
#'   window bounds from the data when `start` or `end` is `NULL`.
#' @param signal_threshold Numeric between 0 and 1. When auto-detecting, the
#'   smallest local mean signal that counts as eluting material, as a fraction
#'   of the largest local mean. Default is `0.002`. In a noisy trace the limit
#'   rises to three standard errors of the local mean, whichever is larger.
#' @param scope Whether auto-detection runs on each `"sample"` (the default) or
#'   finds one window for all `"training"` samples together. A training window
#'   is fixed at `prep()` and can cut off a new sample that elutes elsewhere.
#' @param extend_beyond_cal Numeric. Fraction of calibration range to extend
#'   beyond the maximum calibration point for capturing low MW species.
#'   Default is `0.5` (50% extension). Only used when calibration info is
#'   available via `calibration_range`.
#' @param calibration_range Optional numeric vector `c(min, max)` specifying

#'   the calibration range in x-axis units. When provided, auto-detection
#'   respects these bounds and applies `extend_beyond_cal`.
#' @param min_window_width Numeric. Minimum window width to ensure valid
#'   integration. Default is `1.0` (1 mL for SEC).
#' @param role Not used by this step since no new variables are created.
#' @param trained A logical to indicate if the quantities for preprocessing
#'   have been estimated.
#' @param skip A logical. Should the step be skipped when the recipe is baked?
#' @param id A character string that is unique to this step to identify it.
#'
#' @return An updated version of `recipe` with the new step added to the
#'   sequence of any existing operations. An `.integration_window` column
#'   will be added containing a tibble with `start` and `end` for each sample.
#'
#' @details
#' The integration window defines the x-axis region used for molecular weight
#' calculations. For SEC/GPC, this typically corresponds to elution volume.
#'
#' **Auto-detection algorithm:**
#' 1. Estimate detector noise from the point-to-point scatter and from how far
#'    the smoothed trace falls below zero. The second allows for detectors that
#'    filter their output, whose neighbouring readings move together
#' 2. Find runs where the local mean exceeds `signal_threshold` and the noise
#' 3. Keep each run with at least 2% of the largest run's area, so that a
#'    separated second population is included and baseline spikes are not
#' 4. Take the span from the first kept run to the last and extend each side by
#'    3% of its width
#' 5. If `calibration_range` is provided, constrain the start to the calibration
#'    minimum and allow `extend_beyond_cal` beyond the maximum
#' 6. Ensure the minimum window width
#'
#' Correct the baseline first. An offset looks like signal and pushes the window
#' to the ends of the trace, which gives a warning. A solvent or system peak also
#' counts as a population. Mark it with [step_sec_exclude_regions()] before this
#' step, or set `end` before it. Detection skips regions excluded from
#' integration.
#'
#' Detection limits cut the ends of a broad distribution. In simulated traces
#' with 1% noise, Mz was about 5% low at a dispersity of 4, while Mn and Mw
#' stayed within 1%.
#'
#' Real detectors filter their signal, which costs more. With noise modelled on
#' measured fluorescence, RI, UV and FID baselines at 1% of peak height, Mz was 4%
#' to 8% low at a dispersity of 2, and Mn and Mw were typically within 1% to 2%.
#'
#' **Output format:**
#' The `.integration_window` column contains a list of tibbles, one per row,
#' each with columns:
#' - `start`: Start of integration window
#' - `end`: End of integration window
#'
#' # Tidying
#'
#' When you [`tidy()`][recipes::tidy.recipe()] this step, a tibble with columns
#' `terms`, `start`, `end`, `auto_detect`, and `id` is returned.
#'
#' @seealso [step_sec_mw_averages()] which uses the integration window,
#'   [step_sec_conventional_cal()] for calibration.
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
#'
#' rec <- recipe(ri_signal + elution_time ~ sample_id, data = run) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_baseline()
#'
#' # Auto-detect integration window
#' result <- rec |>
#'   step_sec_integration_window() |>
#'   prep() |>
#'   bake(new_data = NULL)
#' result$.integration_window[[1]]
#'
#' # Explicit window bounds
#' result <- rec |>
#'   step_sec_integration_window(start = 14, end = 17) |>
#'   prep() |>
#'   bake(new_data = NULL)
#' result$.integration_window[[1]]
#'
#' # With calibration constraints
#' result <- rec |>
#'   step_sec_integration_window(
#'     calibration_range = c(14.5, 20),
#'     extend_beyond_cal = 0.5
#'   ) |>
#'   prep() |>
#'   bake(new_data = NULL)
#' result$.integration_window[[1]]
step_sec_integration_window <- function(
  recipe,
  measures = NULL,
  start = NULL,
  end = NULL,
  auto_detect = TRUE,
  signal_threshold = 0.002,
  extend_beyond_cal = 0.5,
  calibration_range = NULL,
  min_window_width = 1.0,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_integration_window"),
  scope = c("sample", "training")
) {
  scope <- match.arg(scope)

  # Validate parameters

  if (!is.null(start) && (!is.numeric(start) || length(start) != 1)) {
    cli::cli_abort("{.arg start} must be a single numeric value or NULL.")
  }
  if (!is.null(end) && (!is.numeric(end) || length(end) != 1)) {
    cli::cli_abort("{.arg end} must be a single numeric value or NULL.")
  }
  if (!is.null(start) && !is.null(end) && start >= end) {
    cli::cli_abort("{.arg start} must be less than {.arg end}.")
  }
  if (!is.logical(auto_detect) || length(auto_detect) != 1) {
    cli::cli_abort("{.arg auto_detect} must be TRUE or FALSE.")
  }
  if (
    !is.numeric(signal_threshold) ||
      length(signal_threshold) != 1 ||
      signal_threshold <= 0 ||
      signal_threshold >= 1
  ) {
    cli::cli_abort(
      "{.arg signal_threshold} must be a number between 0 and 1 (exclusive)."
    )
  }
  if (
    !is.numeric(extend_beyond_cal) ||
      length(extend_beyond_cal) != 1 ||
      extend_beyond_cal < 0
  ) {
    cli::cli_abort("{.arg extend_beyond_cal} must be a non-negative number.")
  }
  if (!is.null(calibration_range)) {
    if (!is.numeric(calibration_range) || length(calibration_range) != 2) {
      cli::cli_abort(
        "{.arg calibration_range} must be a numeric vector of length 2."
      )
    }
    if (calibration_range[1] >= calibration_range[2]) {
      cli::cli_abort(
        "{.arg calibration_range} first element must be less than second."
      )
    }
  }
  if (
    !is.numeric(min_window_width) ||
      length(min_window_width) != 1 ||
      min_window_width <= 0
  ) {
    cli::cli_abort("{.arg min_window_width} must be a positive number.")
  }

  # Warn if both explicit bounds and auto_detect
  if (!is.null(start) && !is.null(end) && auto_detect) {
    cli::cli_inform(
      c(
        "i" = "Both {.arg start} and {.arg end} provided.",
        "i" = "{.arg auto_detect} will be ignored."
      )
    )
  }

  recipes::add_step(
    recipe,
    step_sec_integration_window_new(
      measures = measures,
      start = start,
      end = end,
      auto_detect = auto_detect,
      signal_threshold = signal_threshold,
      extend_beyond_cal = extend_beyond_cal,
      calibration_range = calibration_range,
      min_window_width = min_window_width,
      computed_start = NULL,
      computed_end = NULL,
      scope = scope,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_integration_window_new <- function(
  measures,
  start,
  end,
  auto_detect,
  signal_threshold,
  extend_beyond_cal,
  calibration_range,
  min_window_width,
  computed_start,
  computed_end,
  scope,
  role,
  trained,
  skip,
  id
) {
  recipes::step(
    subclass = "sec_integration_window",
    measures = measures,
    start = start,
    end = end,
    auto_detect = auto_detect,
    signal_threshold = signal_threshold,
    extend_beyond_cal = extend_beyond_cal,
    calibration_range = calibration_range,
    min_window_width = min_window_width,
    computed_start = computed_start,
    computed_end = computed_end,
    scope = scope,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' @export
prep.step_sec_integration_window <- function(x, training, info = NULL, ...) {
  check_for_measure(training)

  # Resolve which columns to process
  if (is.null(x$measures)) {
    measure_cols <- find_measure_cols(training)
    # A molecular-weight curve covers the whole axis and is not a signal.
    is_mw_curve <- vapply(
      training[measure_cols],
      function(curve) !is.null(attr(curve, "sec_mw_curve", exact = TRUE)),
      logical(1)
    )
    measure_cols <- measure_cols[!is_mw_curve]
  } else {
    measure_cols <- x$measures
  }

  # Determine final window bounds
  if (!is.null(x$start) && !is.null(x$end)) {
    # Both explicitly provided
    computed_start <- x$start
    computed_end <- x$end
  } else if (x$auto_detect) {
    # Summarize the training data. With sample scope, bake() repeats detection
    # for each row and these limits are reported by tidy() only.
    curves <- unlist(
      lapply(training[measure_cols], as.list),
      recursive = FALSE
    )
    excluded <- .row_exclusions(training, x$start, x$end)
    excluded <- rep(excluded, length(measure_cols))
    bounds <- .detect_integration_window(
      curves,
      excluded,
      signal_threshold = x$signal_threshold,
      calibration_range = x$calibration_range,
      extend_beyond_cal = x$extend_beyond_cal,
      min_window_width = x$min_window_width
    )
    if (is.na(bounds$start)) {
      cli::cli_abort(
        "No finite elution locations were found in the selected measure columns."
      )
    }
    if (!identical(x$scope, "sample")) {
      .warn_window_quality(list(bounds))
    }
    computed_start <- x$start %||% bounds$start
    computed_end <- x$end %||% bounds$end
  } else {
    # No auto-detect and missing bounds
    if (is.null(x$start) || is.null(x$end)) {
      cli::cli_abort(
        c(
          "Cannot determine integration window.",
          "i" = "Either provide both {.arg start} and {.arg end}, or set {.arg auto_detect = TRUE}."
        )
      )
    }
    computed_start <- x$start
    computed_end <- x$end
  }

  # Validate computed window
  if (computed_end - computed_start < x$min_window_width) {
    center <- (computed_start + computed_end) / 2
    half_width <- x$min_window_width / 2
    computed_start <- center - half_width
    computed_end <- center + half_width
    cli::cli_inform(
      c(
        "i" = "Integration window expanded to meet minimum width.",
        "i" = "Window: {round(computed_start, 2)} to {round(computed_end, 2)}"
      )
    )
  }

  step_sec_integration_window_new(
    measures = measure_cols,
    start = x$start,
    end = x$end,
    auto_detect = x$auto_detect,
    signal_threshold = x$signal_threshold,
    extend_beyond_cal = x$extend_beyond_cal,
    calibration_range = x$calibration_range,
    min_window_width = x$min_window_width,
    computed_start = computed_start,
    computed_end = computed_end,
    scope = x$scope %||% "training",
    role = x$role,
    trained = TRUE,
    skip = x$skip,
    id = x$id
  )
}

#' @export
bake.step_sec_integration_window <- function(object, new_data, ...) {
  per_sample <- identical(object$scope, "sample") &&
    isTRUE(object$auto_detect) &&
    (is.null(object$start) || is.null(object$end))

  if (per_sample) {
    excluded <- .row_exclusions(new_data, object$start, object$end)
    windows <- lapply(seq_len(nrow(new_data)), function(i) {
      curves <- lapply(object$measures, function(col) new_data[[col]][[i]])
      .detect_integration_window(
        curves,
        rep(excluded[i], length(curves)),
        signal_threshold = object$signal_threshold,
        calibration_range = object$calibration_range,
        extend_beyond_cal = object$extend_beyond_cal,
        min_window_width = object$min_window_width
      )
    })
    .warn_window_quality(windows)
    window_list <- lapply(windows, function(window) {
      if (is.na(window$start)) {
        return(NULL)
      }
      start <- object$start %||% window$start
      end <- object$end %||% window$end
      if (start >= end) {
        cli::cli_abort(
          "The fixed window limit leaves no detected signal in at least one chromatogram; set both {.arg start} and {.arg end}."
        )
      }
      tibble::as_tibble(.widen_window(start, end, object$min_window_width))
    })
  } else {
    window_list <- lapply(seq_len(nrow(new_data)), function(i) {
      tibble::tibble(
        start = object$computed_start,
        end = object$computed_end
      )
    })
  }

  new_data[[".integration_window"]] <- window_list

  tibble::as_tibble(new_data)
}

#' @export
print.step_sec_integration_window <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  if (x$trained) {
    cat(
      glue::glue(
        "SEC integration window [{round(x$computed_start, 2)}, ",
        "{round(x$computed_end, 2)}]"
      )
    )
  } else {
    if (!is.null(x$start) && !is.null(x$end)) {
      cat(
        glue::glue(
          "SEC integration window [{x$start}, {x$end}] (explicit)"
        )
      )
    } else if (x$auto_detect) {
      cat("SEC integration window [auto-detect]")
    } else {
      cat("SEC integration window [not configured]")
    }
  }
  cat("\n")

  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_integration_window <- function(x, ...) {
  if (recipes::is_trained(x)) {
    terms_val <- x$measures
    start_val <- x$computed_start
    end_val <- x$computed_end
  } else {
    terms_val <- "<all measure columns>"
    start_val <- x$start %||% NA_real_
    end_val <- x$end %||% NA_real_
  }

  tibble::tibble(
    terms = terms_val,
    start = start_val,
    end = end_val,
    auto_detect = x$auto_detect,
    extend_beyond_cal = x$extend_beyond_cal,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_integration_window <- function(x, ...) {
  c("measure.sec", "measure")
}

# ==============================================================================
# Auto-detection helpers
# ==============================================================================

#' Find one window for a set of curves
#'
#' @param curves List of measurements that share an elution axis.
#' @param excluded List with the excluded regions of each curve.
#' @return List with `start`, `end`, `detected`, `truncated` and `below_zero`.
#' @noRd
.detect_integration_window <- function(
  curves,
  excluded,
  signal_threshold,
  calibration_range,
  extend_beyond_cal,
  min_window_width
) {
  present <- vapply(
    curves,
    function(m) !is.null(m) && nrow(m) > 0,
    logical(1)
  )
  curves <- curves[present]
  spans <- Map(
    function(m, regions) {
      .sec_signal_span(
        m$location,
        m$value,
        signal_threshold,
        excluded = regions
      )
    },
    curves,
    excluded[present]
  )
  found <- !vapply(spans, is.null, logical(1))

  if (!any(found)) {
    locations <- unlist(lapply(curves, function(m) m$location))
    locations <- locations[is.finite(locations)]
    if (length(locations) == 0) {
      return(list(
        start = NA_real_,
        end = NA_real_,
        detected = FALSE,
        truncated = FALSE,
        below_zero = 0
      ))
    }
    return(list(
      start = min(locations),
      end = max(locations),
      detected = FALSE,
      truncated = FALSE,
      below_zero = 0
    ))
  }

  spans <- spans[found]
  start <- min(vapply(spans, function(x) x$start, numeric(1)))
  end <- max(vapply(spans, function(x) x$end, numeric(1)))
  truncated <- any(vapply(spans, function(x) x$truncated, logical(1)))
  below_zero <- max(vapply(spans, function(x) x$below_zero, numeric(1)))

  if (!is.null(calibration_range)) {
    width <- diff(calibration_range)
    limited_start <- max(start, calibration_range[1])
    limited_end <- min(end, calibration_range[2] + extend_beyond_cal * width)
    if (limited_start < limited_end) {
      start <- limited_start
      end <- limited_end
    } else {
      cli::cli_warn(
        "The detected signal lies outside {.arg calibration_range}, so the calibration limits were not applied."
      )
    }
  }

  window <- .widen_window(start, end, min_window_width)
  c(
    window,
    list(detected = TRUE, truncated = truncated, below_zero = below_zero)
  )
}

#' Regions that detection leaves out, one entry per row
#'
#' These are the regions excluded from integration and everything beyond a
#' fixed window limit.
#' @noRd
.row_exclusions <- function(data, start = NULL, end = NULL) {
  beyond <- data.frame(
    start = c(if (!is.null(start)) -Inf, end),
    end = c(start, if (!is.null(end)) Inf)
  )
  lapply(seq_len(nrow(data)), function(i) {
    # The window column, if any, is about to be replaced, so do not read it.
    metadata <- .sec_row_integration_metadata(
      data[setdiff(names(data), ".integration_window")],
      i
    )
    regions <- metadata$excluded_regions[c("start", "end")]
    rbind(tibble::as_tibble(regions), beyond)
  })
}

#' @noRd
.widen_window <- function(start, end, min_window_width) {
  if (end - start < min_window_width) {
    center <- (start + end) / 2
    start <- center - min_window_width / 2
    end <- center + min_window_width / 2
  }
  list(start = start, end = end)
}

#' @noRd
.warn_window_quality <- function(windows) {
  missed <- sum(!vapply(windows, function(x) x$detected, logical(1)))
  if (missed > 0) {
    cli::cli_warn(c(
      "No signal above noise was found in {missed} chromatogram{?s}.",
      "i" = "The whole trace is used there. Molecular weights calculated from it describe noise."
    ))
  }
  truncated <- sum(vapply(windows, function(x) x$truncated, logical(1)))
  if (truncated > 0) {
    cli::cli_warn(c(
      "Signal reaches the end of the trace in {truncated} chromatogram{?s}.",
      "i" = "Correct the baseline first, or set {.arg start} and {.arg end}."
    ))
  }
  below_zero <- vapply(windows, function(x) x$below_zero, numeric(1))
  low <- sum(below_zero > 0.025)
  if (low > 0) {
    worst <- round(100 * max(below_zero), 1)
    cli::cli_warn(
      c(
        "The baseline falls below zero in {low} chromatogram{?s}, by up to {worst}% of the highest signal.",
        "x" = "Weak signal near the edges of the polymer cannot be told apart from it, so the window is narrower.",
        "i" = "Plot the trace. If the baseline curves, try {.fn measure::step_measure_baseline_arpls} instead of a straight line."
      ),
      class = "measure_sec_negative_baseline"
    )
  }
  invisible(windows)
}
