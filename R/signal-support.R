# Helpers for separating eluting material from detector noise. The signal is
# sampled at any rate and in any elution unit, so every length is relative to
# the trace or to the detected region rather than fixed in minutes or mL.

#' Estimate white detector noise from second differences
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

#' Find the span that holds significant signal in one chromatogram
#'
#' A point belongs to a population when the local mean rises above both
#' `signal_threshold` (a fraction of the tallest local mean) and three standard
#' errors of that mean. A run of points is kept when its area is at least
#' `min_area` of the largest run and five standard errors above zero. Every kept
#' population falls inside the span, so a separated second peak is retained
#' while isolated baseline excursions are not.
#'
#' @return `NULL` when nothing rises above noise. Otherwise a list with `start`
#'   and `end` in axis units, and `truncated`, which is `TRUE` when significant
#'   signal reaches an end of the trace.
#' @noRd
.sec_signal_span <- function(
  location,
  value,
  signal_threshold = 0.002,
  min_area = 0.02,
  padding = 0.03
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

  # A detector can report an inverted response.
  if (abs(min(value)) > abs(max(value))) {
    value <- -value
  }

  n <- length(value)
  noise <- .sec_noise_sd(value)
  half <- max(1L, floor(n * 0.02))
  index <- seq_len(n)
  first <- pmax(1L, index - half)
  last <- pmin(n, index + half)
  count <- last - first + 1
  running <- c(0, cumsum(value))
  local_mean <- (running[last + 1] - running[first]) / count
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

  area <- (running[run_end + 1] - running[run_start])
  area_error <- noise * sqrt(run_end - run_start + 1)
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
    truncated = lower == 1L || upper == n
  )
}
