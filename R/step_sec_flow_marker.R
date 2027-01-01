# ==============================================================================
# step_sec_flow_marker
#
# Flow marker detection and correction for SEC/GPC data
# ==============================================================================

#' Flow Marker Correction for SEC/GPC
#'
#' `step_sec_flow_marker()` creates a *specification* of a recipe step that
#' detects a flow marker peak (typically toluene or other small molecule) and
#' applies a linear correction to align retention times/volumes across runs.
#'
#' @param recipe A recipe object.
#' @param measures Character vector of measure column names to correct.
#'   If `NULL`, uses all measure columns.
#' @param marker_range Numeric vector of length 2 specifying the expected
#'   elution range `c(min, max)` where the flow marker peak is expected.
#'   Required unless `auto_detect = TRUE` with `expected_volume` specified.
#' @param target_volume The target elution volume to align the flow marker to.
#'   If `NULL` (default), uses the first value of `marker_range`.
#' @param auto_detect Logical. If `TRUE` (default), finds the sharpest peak within
#'   `marker_range`. If `FALSE`, uses the largest signal within range.
#' @param min_peak_height Minimum peak height (in signal units) for a valid
#'   flow marker detection. Peaks below this threshold are ignored.
#'   Default is `NULL` (no minimum).
#' @param store_correction Logical. If `TRUE`, stores the correction factor
#'   as a column named `flow_marker_correction`. Default is `TRUE`.
#' @param role Role for generated columns.
#' @param trained Logical indicating if the step has been trained.
#' @param skip Logical. Should the step be skipped when baking?
#' @param id Unique step identifier.
#'
#' @return An updated recipe with the new step added.
#'
#' @details
#' Flow marker correction compensates for small variations in flow rate between
#' runs. A flow marker is a small molecule (often toluene) that elutes near the
#' total permeation volume and provides a reference point for alignment.
#'
#' **Correction Algorithm:**
#'
#' 1. Find the flow marker peak within `marker_range`
#' 2. Calculate the shift: `correction = observed_volume - target_volume`
#' 3. Apply linear correction: `corrected_volume = original_volume - correction`
#'
#' **Auto-Detection:**
#'
#' When `auto_detect = TRUE`, the step looks for the sharpest upward peak in the
#' range that stands clear of the noise. It judges sharpness from parabolas
#' fitted to windows of several widths, and compares it with the scatter over the
#' whole trace. The tail of a polymer peak or a broad hump can therefore be taller
#' than the marker. The marker position is interpolated between readings.
#'
#' If no peak stands clear of the noise, the step warns and leaves that sample
#' uncorrected.
#'
#' The marker must be a positive peak. For a negative one use
#' `auto_detect = FALSE`, which takes the largest signal in either direction.
#' Spikes of one reading are ignored, but longer ones can be mistaken for the
#' marker.
#'
#' **Prerequisites:**
#' - Should be applied before calibration and MW calculations
#' - Best applied after baseline correction
#'
#' @family sec-preprocessing
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # The same sample in two runs. The marker elutes at 18.5 mL, and everything is
#' # 0.1 mL late in the second run
#' volume <- seq(8, 20, by = 0.02)
#' signal <- function(shift) {
#'   exp(-(volume - 13 - shift)^2 / (2 * 0.5^2)) +
#'     0.3 * exp(-(volume - 18.5 - shift)^2 / (2 * 0.08^2))
#' }
#' runs <- data.frame(
#'   sample_id = rep(c("run 1", "run 2"), each = length(volume)),
#'   volume = rep(volume, 2),
#'   ri_signal = c(signal(0), signal(0.1))
#' )
#'
#' result <- recipe(ri_signal + volume ~ sample_id, data = runs) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(volume),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_flow_marker(
#'     marker_range = c(18, 19),
#'     target_volume = 18.5
#'   ) |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' # The correction in mL, and the position of the polymer peak after it
#' result$flow_marker_correction
#' vapply(
#'   result$ri,
#'   function(x) x$location[which.max(x$value)],
#'   numeric(1)
#' )
step_sec_flow_marker <- function(
  recipe,
  measures = NULL,
  marker_range = NULL,
  target_volume = NULL,
  auto_detect = TRUE,
  min_peak_height = NULL,
  store_correction = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_flow_marker")
) {
  # Validate marker_range

  if (is.null(marker_range)) {
    cli::cli_abort(
      c(
        "{.arg marker_range} is required.",
        "i" = "Specify the expected elution range for the flow marker, e.g., {.code c(18, 20)}."
      )
    )
  }

  if (!is.numeric(marker_range) || length(marker_range) != 2) {
    cli::cli_abort(
      "{.arg marker_range} must be a numeric vector of length 2."
    )
  }

  if (marker_range[1] >= marker_range[2]) {
    cli::cli_abort(
      "{.arg marker_range} must be in order: {.code c(min, max)}."
    )
  }

  # Set default target volume
  if (is.null(target_volume)) {
    target_volume <- marker_range[1]
  }

  if (!is.numeric(target_volume) || length(target_volume) != 1) {
    cli::cli_abort(
      "{.arg target_volume} must be a single numeric value."
    )
  }

  if (!is.null(min_peak_height)) {
    if (!is.numeric(min_peak_height) || length(min_peak_height) != 1) {
      cli::cli_abort(
        "{.arg min_peak_height} must be a single numeric value."
      )
    }
  }

  recipes::add_step(
    recipe,
    step_sec_flow_marker_new(
      measures = measures,
      marker_range = marker_range,
      target_volume = target_volume,
      auto_detect = auto_detect,
      min_peak_height = min_peak_height,
      store_correction = store_correction,
      role = role,
      trained = trained,
      skip = skip,
      id = id
    )
  )
}

step_sec_flow_marker_new <- function(
  measures,
  marker_range,
  target_volume,
  auto_detect,
  min_peak_height,
  store_correction,
  role,
  trained,
  skip,
  id
) {
  recipes::step(
    subclass = "sec_flow_marker",
    measures = measures,
    marker_range = marker_range,
    target_volume = target_volume,
    auto_detect = auto_detect,
    min_peak_height = min_peak_height,
    store_correction = store_correction,
    role = role,
    trained = trained,
    skip = skip,
    id = id
  )
}

#' @export
prep.step_sec_flow_marker <- function(x, training, info = NULL, ...) {
  check_for_measure(training)

  if (is.null(x$measures)) {
    measures <- find_measure_cols(training)
  } else {
    measures <- x$measures
  }

  if (length(measures) == 0) {
    cli::cli_abort("No measure columns found in data.")
  }

  step_sec_flow_marker_new(
    measures = measures,
    marker_range = x$marker_range,
    target_volume = x$target_volume,
    auto_detect = x$auto_detect,
    min_peak_height = x$min_peak_height,
    store_correction = x$store_correction,
    role = x$role,
    trained = TRUE,
    skip = x$skip,
    id = x$id
  )
}

#' Detect flow marker peak in a chromatogram
#'
#' @param location Numeric vector of elution positions
#' @param value Numeric vector of signal values
#' @param marker_range Numeric vector c(min, max) for search range
#' @param auto_detect Logical, find the sharpest peak instead of the maximum
#' @param min_peak_height Minimum peak height threshold
#'
#' @return Position of the marker, or `NA` when there is none
#' @noRd
.detect_flow_marker <- function(
  location,
  value,
  marker_range,
  auto_detect = TRUE,
  min_peak_height = NULL
) {
  min_peak_height <- min_peak_height %||% 0
  is_eligible <- function(location, value) {
    location >= marker_range[1] &
      location <= marker_range[2] &
      abs(value) >= min_peak_height
  }

  valid <- is.finite(location) & is.finite(value)
  location <- location[valid]
  value <- value[valid]
  eligible <- is_eligible(location, value)
  if (sum(eligible) < 3) {
    return(NA_real_)
  }

  if (auto_detect && sum(eligible) >= 10) {
    trace <- .sec_regular_trace(location, value)
    return(
      .sec_sharpest_peak(
        trace$location,
        trace$value,
        is_eligible(trace$location, trace$value)
      )
    )
  }

  location[eligible][which.max(abs(value[eligible]))]
}

#' Sort a trace and put it on an even grid, unless it already has one
#' @noRd
.sec_regular_trace <- function(location, value) {
  order <- order(location)
  location <- location[order]
  value <- value[order]

  even <- seq(
    location[1],
    location[length(location)],
    length.out = length(location)
  )
  spacing <- even[2] - even[1]
  if (max(abs(diff(location) - spacing)) > 0.01 * spacing) {
    value <- stats::approx(location, value, even, ties = mean)$y
    location <- even
  }
  list(location = location, value = value)
}

#' Replace one-reading spikes with the mean of their neighbours
#'
#' A spike is sharper than any peak. It departs from its neighbours by far more
#' than the noise while they agree with the readings beyond them. Beside the top
#' of a real peak the signal is already falling. Smoothing every reading instead
#' would change the noise and cause false detections.
#' @noRd
.sec_without_spikes <- function(value) {
  n <- length(value)
  if (n < 5) {
    return(value)
  }
  inner <- seq(3, n - 2)
  beside <- (value[inner - 1] + value[inner + 1]) / 2
  beyond <- (value[inner - 2] + value[inner + 2]) / 2
  departure <- abs(value[inner] - beside)
  is_spike <- departure > 6 * .sec_noise_sd(value) &
    abs(beside - beyond) < 0.2 * departure
  value[inner[is_spike]] <- beside[is_spike]
  value
}

#' Find the sharpest peak that noise cannot explain
#'
#' Sharpness is the downward curvature of a parabola fitted to a window around
#' each point. A sloping or broad background has almost none. Narrow windows
#' follow a sharp peak best, but noise bends them too, so several widths are
#' tried and the curvature has to exceed `min_z` times its usual scatter over the
#' whole trace.
#'
#' Each width proposes its sharpest significant peak. The window there is then
#' widened while the peak stands out better from the noise, which averages more
#' readings into its position. Widening stops before the window reaches far past
#' the peak, where a tail or a neighbour would pull the position away.
#'
#' The side of a peak outside the eligible region can reach into it. Only tops
#' count, and a proposal whose widened window settles outside is passed over.
#'
#' @param eligible Points where the peak may be.
#' @return Position of the peak, interpolated between readings, or `NA`.
#' @noRd
.sec_sharpest_peak <- function(location, value, eligible, min_z = 5) {
  n <- length(value)
  half_widths <- unique(round(2 * 1.4^(0:20)))
  half_widths <- half_widths[2 * half_widths + 1 <= sum(eligible) / 2]
  if (length(half_widths) == 0) {
    return(NA_real_)
  }

  value <- .sec_without_spikes(value)

  weights <- lapply(half_widths, function(half) {
    offset <- seq(-half, half)
    weight <- mean(offset^2) - offset^2
    2 * weight / abs(sum(weight * offset^2))
  })
  curvature <- lapply(weights, function(weight) {
    as.numeric(stats::filter(value, weight, sides = 2))
  })
  noise <- .sec_noise_sd(value)
  score <- Map(curvature, weights, f = function(bend, weight) {
    scatter <- stats::mad(bend, na.rm = TRUE)
    if (.sec_peak_fills_trace(bend, eligible, length(weight))) {
      scatter <- min(scatter, noise * sqrt(sum(weight^2)))
    }
    # Rounding error in a noise-free trace is not a peak
    bend / max(scatter, 1e-9 * max(abs(bend), na.rm = TRUE))
  })

  refine <- function(width, peak) {
    first_bend <- curvature[[width]][peak]
    while (width < length(half_widths)) {
      reach <- half_widths[width + 1]
      near <- seq(max(1, peak - reach), min(n, peak + reach))
      wider_score <- score[[width + 1]][near]
      if (all(is.na(wider_score))) {
        break
      }
      candidate <- near[which.max(wider_score)]
      if (
        score[[width + 1]][candidate] <= score[[width]][peak] ||
          curvature[[width + 1]][candidate] < 0.3 * first_bend
      ) {
        break
      }
      width <- width + 1
      peak <- candidate
    }
    c(width = width, peak = peak, bend = curvature[[width]][peak])
  }

  proposals <- list()
  for (width in seq_along(half_widths)) {
    bend <- curvature[[width]]
    is_top <- bend >= c(NA, bend[-n]) & bend >= c(bend[-1], NA)
    tops <- which(eligible & is_top & score[[width]] >= min_z)
    for (top in tops[order(bend[tops], decreasing = TRUE)]) {
      proposal <- refine(width, top)
      if (eligible[proposal[["peak"]]]) {
        proposals[[length(proposals) + 1]] <- proposal
        break
      }
    }
  }
  if (length(proposals) == 0) {
    return(NA_real_)
  }
  bends <- vapply(proposals, function(x) x[["bend"]], numeric(1))
  best <- proposals[[which.max(bends)]]

  # Vertex of the parabola through the curvature maximum and its neighbours
  peak <- best[["peak"]]
  around <- curvature[[best[["width"]]]][peak + c(-1, 0, 1)]
  bend <- around[1] - 2 * around[2] + around[3]
  shift <- if (!is.na(bend) && bend < 0) {
    max(-0.5, min(0.5, (around[1] - around[3]) / (2 * bend)))
  } else {
    0
  }
  position <- location[peak] + shift * (location[2] - location[1])
  min(max(position, min(location[eligible])), max(location[eligible]))
}

#' Whether the sharpest peak covers too much of the trace to judge the noise
#'
#' A peak bends the trace over about seven of its standard deviations, and curves
#' downward over two of them. When that is most of the trace, as after cropping
#' close to the marker, the usual curvature is the peak's own.
#'
#' The downward part must be wider than the window, because noise rarely bends
#' further than that. A hump or wave in the baseline is ruled out in two ways:
#' the downward part must end on both sides within the trace, and it must be
#' narrower than half the eligible region.
#' @noRd
.sec_peak_fills_trace <- function(bend, eligible, window) {
  known <- !is.na(bend)
  bend <- bend[known]
  runs <- rle(bend > 0)
  run <- rep(seq_along(runs$lengths), runs$lengths)
  peak <- run[which.max(ifelse(eligible[known], bend, -Inf))]
  downward <- runs$lengths[peak]
  peak > 1 &&
    peak < length(runs$lengths) &&
    runs$values[peak] &&
    downward > window &&
    downward > length(eligible) / 6 &&
    downward < sum(eligible) / 2
}

#' @export
bake.step_sec_flow_marker <- function(object, new_data, ...) {
  measures <- object$measures
  marker_range <- object$marker_range
  target_volume <- object$target_volume
  auto_detect <- object$auto_detect
  min_peak_height <- object$min_peak_height
  store_correction <- object$store_correction

  # Use the first measure column for flow marker detection
  detection_col <- measures[1]

  # Calculate correction for each sample and apply to all measure columns
  corrections <- numeric(nrow(new_data))

  for (i in seq_len(nrow(new_data))) {
    m <- new_data[[detection_col]][[i]]

    marker <- .detect_flow_marker(
      location = m$location,
      value = m$value,
      marker_range = marker_range,
      auto_detect = auto_detect,
      min_peak_height = min_peak_height
    )

    if (!is.na(marker)) {
      corrections[i] <- marker - target_volume
    } else {
      corrections[i] <- 0
      cli::cli_warn(
        "Row {i}: Flow marker not detected in range [{marker_range[1]}, {marker_range[2]}]. No correction applied."
      )
    }
  }

  # Apply correction to all measure columns
  for (col in measures) {
    new_data[[col]] <- new_measure_list(
      purrr::map2(
        new_data[[col]],
        corrections,
        function(m, corr) {
          new_measure_tbl(
            location = m$location - corr,
            value = m$value
          )
        }
      )
    )
  }

  # Store correction if requested
  if (store_correction) {
    new_data$flow_marker_correction <- corrections
  }

  tibble::as_tibble(new_data)
}

#' @export
print.step_sec_flow_marker <- function(
  x,
  width = max(20, options()$width - 30),
  ...
) {
  title <- glue::glue(
    "SEC flow marker correction (range: [{x$marker_range[1]}, {x$marker_range[2]}], target: {x$target_volume})"
  )

  if (x$trained) {
    cat(title, "\n", sep = "")
  } else {
    cat(title, " [untrained]\n", sep = "")
  }

  invisible(x)
}

#' @rdname tidy.step_sec
#' @export
#' @keywords internal
tidy.step_sec_flow_marker <- function(x, ...) {
  tibble::tibble(
    marker_range_min = x$marker_range[1],
    marker_range_max = x$marker_range[2],
    target_volume = x$target_volume,
    auto_detect = x$auto_detect,
    id = x$id
  )
}

#' @rdname required_pkgs.step_sec
#' @export
#' @keywords internal
required_pkgs.step_sec_flow_marker <- function(x, ...) {
  c("measure.sec", "measure")
}
