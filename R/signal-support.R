# Helpers for separating eluting material from detector noise. The signal is
# sampled at any rate and in any elution unit, so every length is relative to
# the trace or to the detected region rather than fixed in minutes or mL.

#' Estimate point-to-point detector noise from second differences
#'
#' Second differences remove a locally linear signal, and the median absolute
#' deviation ignores the few points on steep peak flanks. Smoothing beforehand
#' makes neighbouring points agree and leads to an underestimate.
#' @noRd
.sec_noise_sd <- function(value) {
  value <- value[is.finite(value)]
  if (length(value) < 5) {
    return(0)
  }
  stats::mad(diff(value, differences = 2)) / sqrt(6)
}

#' Which locations lie outside every excluded region
#' @noRd
.sec_outside_regions <- function(location, excluded) {
  keep <- rep(TRUE, length(location))
  for (i in seq_len(NROW(excluded))) {
    keep <- keep &
      (location < excluded$start[i] | location > excluded$end[i])
  }
  keep
}

#' Running mean over about 4% of the trace
#' @return A list with the `mean` and `count` of points at each position.
#' @noRd
.sec_local_mean <- function(value) {
  n <- length(value)
  half <- max(1L, floor(n * 0.02))
  index <- seq_len(n)
  first <- pmax(1L, index - half)
  last <- pmin(n, index + half)
  count <- last - first + 1
  running <- c(0, cumsum(value))
  list(mean = (running[last + 1] - running[first]) / count, count = count)
}

#' Noise per point that also describes averages over many points
#'
#' Detectors filter their output, so neighbouring readings move together. Their
#' differences are then far smaller than the noise, and averaging removes less of
#' it than for independent readings. Eluting material only adds signal, so
#' negative local means of a baseline-corrected trace are noise at the scale that
#' matters. The result is the noise of independent readings that would make local
#' means vary as much. It is never below the point-to-point estimate, which is
#' used alone when the baseline sits above zero.
#' @noRd
.sec_effective_noise <- function(value) {
  value <- value[is.finite(value)]
  noise <- .sec_noise_sd(value)
  if (length(value) < 5) {
    return(noise)
  }
  if (abs(min(value)) > abs(max(value))) {
    value <- -value
  }
  local <- .sec_local_mean(value)
  # Rounding leaves tiny negative values in a noise-free trace.
  below <- local$mean < -1e-9 * max(abs(local$mean))
  if (mean(below) < 0.02) {
    return(noise)
  }
  scaled <- abs(local$mean[below]) * sqrt(local$count[below])
  max(noise, stats::median(scaled) / stats::qnorm(0.75))
}

#' Find the span that holds significant signal in one chromatogram
#'
#' A point belongs to a population when the local mean rises above both
#' `signal_threshold` (a fraction of the tallest local mean) and three standard
#' errors of that mean. A run of points is kept when its area is at least
#' `min_area` of the largest run and five standard errors above zero. Areas are
#' weighted by point spacing, so a sparsely sampled peak counts in full. Every
#' kept population falls inside the span, so a separated second peak is retained
#' while isolated baseline excursions are not.
#'
#' @param excluded Regions to leave out, in the form returned by
#'   `.sec_validate_excluded_regions()`. Without this a large excluded solvent
#'   peak would set the scale and hide the polymer.
#' @return `NULL` when nothing rises above noise. Otherwise a list with `start`
#'   and `end` in axis units, `truncated`, which is `TRUE` when significant
#'   signal reaches an end of the trace, `below_zero`, the lowest local mean as a
#'   fraction of the tallest, and `populations`, the number of runs kept.
#' @noRd
.sec_signal_span <- function(
  location,
  value,
  signal_threshold = 0.002,
  min_area = 0.02,
  padding = 0.03,
  excluded = NULL
) {
  valid <- is.finite(location) & is.finite(value)
  location <- location[valid]
  value <- value[valid]
  if (length(value) < 2) {
    return(NULL)
  }
  order <- order(location)
  location <- location[order]
  value <- value[order]

  # Point widths belong to the recorded grid, before any gap is cut.
  width <- .sec_segment_widths(location)
  ends <- range(location)
  keep <- .sec_outside_regions(location, excluded)
  location <- location[keep]
  value <- value[keep]
  width <- width[keep]
  n <- length(value)
  if (n < 2) {
    return(NULL)
  }

  # A detector can report an inverted response.
  if (abs(min(value)) > abs(max(value))) {
    value <- -value
  }

  noise <- .sec_effective_noise(value)
  local <- .sec_local_mean(value)
  local_mean <- local$mean
  count <- local$count
  if (max(local_mean) <= 0) {
    return(NULL)
  }

  above <- local_mean >
    pmax(signal_threshold * max(local_mean), 3 * noise / sqrt(count))
  runs <- rle(above)
  run_end <- cumsum(runs$lengths)
  run_start <- run_end - runs$lengths + 1L
  run_start <- run_start[runs$values]
  run_end <- run_end[runs$values]
  if (length(run_start) == 0) {
    return(NULL)
  }

  weighted <- c(0, cumsum(value * width))
  squared <- c(0, cumsum(width^2))
  area <- weighted[run_end + 1] - weighted[run_start]
  area_error <- noise * sqrt(squared[run_end + 1] - squared[run_start])
  keep <- area > 0 & area >= min_area * max(area) & area > 5 * area_error
  if (!any(keep)) {
    return(NULL)
  }

  lower <- min(run_start[keep])
  upper <- max(run_end[keep])
  start <- location[lower]
  end <- location[upper]
  pad <- padding * (end - start)
  list(
    start = max(location[1], start - pad),
    end = min(location[n], end + pad),
    truncated = start == ends[1] || end == ends[2],
    below_zero = max(0, -min(local_mean)) / max(local_mean),
    populations = sum(keep)
  )
}

#' Stop before a step replaces a column that is already in the data
#'
#' @param output Names of the new columns. The name of each element is the argument
#'   that sets it, for the error message.
#' @param source_col Input column that the step may replace, or `NULL` if there is
#'   none.
#' @noRd
.sec_check_output_collision <- function(
  output,
  data,
  stage = "training",
  source_col = NULL
) {
  taken <- output[output %in% setdiff(names(data), source_col)]
  if (length(taken) > 0) {
    cli::cli_abort(
      c(
        "{cli::qty(taken)}Output column{?s} {.val {unname(taken)}} already
          exist{?s/} in {stage} data.",
        "i" = "{cli::qty(taken)}Choose another name with
          {.arg {unique(names(taken))}}, or rename the existing column{?s}."
      )
    )
  }
  invisible()
}
