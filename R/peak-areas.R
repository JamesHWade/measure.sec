# Peak finding and areas for species percentages in noisy chromatograms.

#' Running mean with a chosen half width
#' @return A list with the `mean` and `count` of points at each position.
#' @noRd
.sec_running_mean <- function(value, half) {
  n <- length(value)
  index <- seq_len(n)
  first <- pmax(1L, index - half)
  last <- pmin(n, index + half)
  count <- last - first + 1
  running <- c(0, cumsum(value))
  list(mean = (running[last + 1] - running[first]) / count, count = count)
}

#' Extend each point in `core` through the neighbouring points in `wide`
#' @noRd
.sec_grow_runs <- function(core, wide) {
  runs <- rle(core | wide)
  id <- rep(seq_along(runs$lengths), runs$lengths)
  (core | wide) & id %in% id[core]
}

#' Prepare a baseline-corrected signal for integration
#'
#' Setting every negative reading to zero turns baseline noise into area. Here
#' noise keeps its sign, so it cancels. Only a dip that stands out from the
#' noise, such as a buffer peak, is set to zero. A trace without noise has no
#' such distinction, so its negative values are all set to zero.
#' @noRd
.sec_integrable_signal <- function(value) {
  value[!is.finite(value)] <- 0
  if (length(value) < 5 || .sec_noise_sd(value) <= 1e-6 * max(abs(value))) {
    return(pmax(value, 0))
  }
  noise <- .sec_effective_noise(value)
  local <- .sec_local_mean(value)
  dip <- .sec_grow_runs(
    local$mean < -3 * noise / sqrt(local$count),
    local$mean < 0
  )
  value[dip] <- pmax(value[dip], 0)
  value
}

#' Areas before, inside and after the main peak
#'
#' `location` must be ascending. The three areas share their boundaries, so they
#' add up to the whole trace. A region whose noise sums below zero has no area.
#' @noRd
.sec_region_areas <- function(location, value, start, end) {
  step <- diff(location) * (value[-1] + value[-length(value)]) / 2
  cumulative <- c(0, cumsum(step))
  total <- cumulative[length(cumulative)]
  at <- stats::approx(location, cumulative, c(start, end), rule = 2)$y
  pmax(c(hmws = at[1], monomer = at[2] - at[1], lmws = total - at[2]), 0)
}

#' Detect peaks in a chromatogram
#'
#' A peak must rise above the valleys beside it by more than noise can. The
#' trace is averaged only as much as its noise requires, so close peaks stay
#' separate in a clean trace.
#' @noRd
.detect_peaks <- function(location, value, min_height_frac = 0.01) {
  n <- length(value)
  if (n < 5) {
    return(list())
  }
  value[!is.finite(value)] <- 0

  noise <- .sec_effective_noise(value)
  min_height <- min_height_frac * max(value)
  if (min_height <= 0) {
    return(list())
  }
  # Points needed for six standard errors to fit under the smallest peak
  wanted <- (6 * noise / min_height)^2
  widest <- max(2, floor(n * 0.02))
  half <- if (n > 10) min(max(2, ceiling((wanted - 1) / 2)), widest) else 0
  local <- .sec_running_mean(value, half)
  smooth <- local$mean
  error <- noise / sqrt(stats::median(local$count))

  # Local maxima, with a flat top counted once
  runs <- rle(smooth)
  level <- c(-Inf, runs$values, -Inf)
  k <- seq_along(runs$values) + 1L
  top <- level[k] > level[k - 1L] & level[k] > level[k + 1L]
  run_end <- cumsum(runs$lengths)
  apex <- (run_end - (runs$lengths - 1L) %/% 2L)[top]
  apex <- apex[apex > 1 & apex < n & smooth[apex] > max(min_height, 3 * error)]

  # Drop the least prominent peak until every one stands clear of its valleys
  valley_between <- function(a, b) min(smooth[a:b])
  repeat {
    if (length(apex) < 2) {
      break
    }
    valley <- mapply(
      valley_between,
      apex[-length(apex)],
      apex[-1]
    )
    lower <- pmin(smooth[apex[-length(apex)]], smooth[apex[-1]])
    drop <- lower - valley
    weakest <- which.min(drop)
    if (drop[weakest] > 6 * error) {
      break
    }
    pair <- c(weakest, weakest + 1L)
    apex <- apex[-pair[which.min(smooth[apex[pair]])]]
  }

  floor_height <- max(min_height * 0.1, error)
  lapply(seq_along(apex), function(j) {
    i <- apex[j]
    first <- if (j == 1) 1L else apex[j - 1]
    last <- if (j == length(apex)) n else apex[j + 1]
    # A peak runs to the baseline or to the valley it shares with a neighbour
    left_valley <- if (j == 1) 1L else first - 1L + which.min(smooth[first:i])
    right_valley <- if (j == length(apex)) {
      n
    } else {
      i - 1L + which.min(smooth[i:last])
    }
    below <- which(smooth < floor_height)
    left <- max(left_valley, below[below < i], 1L)
    right <- min(right_valley, below[below > i], n)
    list(
      apex_idx = i,
      apex_location = location[i],
      apex_value = value[i],
      start_idx = left,
      end_idx = right,
      start_location = location[left],
      end_location = location[right]
    )
  })
}

#' Calculate peak area using trapezoidal integration
#'
#' Works in either axis direction. Noise can sum below zero, which is no area.
#' @noRd
.peak_area <- function(location, value, start_idx, end_idx) {
  if (start_idx >= end_idx) {
    return(0)
  }
  idx <- seq(start_idx, end_idx)
  x <- location[idx]
  y <- value[idx]
  y[is.na(y)] <- 0
  max(0, sum(abs(diff(x)) * (y[-1] + y[-length(y)])) / 2)
}

#' Total area that peak percentages are divided by
#'
#' The peaks and everything outside them are summed apart, and neither may be
#' negative. Noise that sums below zero outside the peaks would otherwise shrink
#' the total and push a peak above 100%. Peaks may touch or overlap.
#' @noRd
.sec_total_area <- function(location, value, peaks) {
  value[is.na(value)] <- 0
  step <- abs(diff(location)) * (value[-1] + value[-length(value)]) / 2
  owner <- integer(length(step))
  for (j in seq_along(peaks)) {
    inside <- seq_along(step) >= peaks[[j]]$start_idx &
      seq_along(step) < peaks[[j]]$end_idx
    owner[inside & owner == 0L] <- j
  }
  sum(pmax(rowsum(step, owner), 0))
}
