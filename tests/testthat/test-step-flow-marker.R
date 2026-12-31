# ==============================================================================
# Tests for step_sec_flow_marker
# ==============================================================================

# Helper to create test data with a flow marker peak
# Uses deterministic data (no random noise) for reproducible tests
create_flow_marker_data <- function(flow_marker_position = 19.0) {
  time <- seq(8, 22, by = 0.05)

  # Main polymer peak at ~14 mL
  polymer_peak <- 100 * dnorm(time, mean = 14, sd = 1.5)

  # Flow marker peak (sharp, small molecule) at specified position
  # Use larger amplitude and sharper peak for clear detection
  flow_marker <- 80 * dnorm(time, mean = flow_marker_position, sd = 0.1)

  # Deterministic signal - no noise for reproducible tests

  signal <- polymer_peak + flow_marker

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = time, value = signal))
  )
  test_data
}

# Helper to create multi-sample data with varying flow marker positions
# Uses deterministic data for reproducible tests
create_multi_sample_flow_data <- function() {
  time <- seq(8, 22, by = 0.05)

  # Sample 1: flow marker at 19.0 mL
  polymer1 <- 100 * dnorm(time, mean = 14, sd = 1.5)
  flow1 <- 80 * dnorm(time, mean = 19.0, sd = 0.1)
  signal1 <- polymer1 + flow1

  # Sample 2: flow marker shifted to 19.1 mL (simulating flow variation)
  polymer2 <- 100 * dnorm(time, mean = 14.1, sd = 1.5)
  flow2 <- 80 * dnorm(time, mean = 19.1, sd = 0.1)
  signal2 <- polymer2 + flow2

  # Sample 3: flow marker at 18.9 mL
  polymer3 <- 100 * dnorm(time, mean = 13.9, sd = 1.5)
  flow3 <- 80 * dnorm(time, mean = 18.9, sd = 0.1)
  signal3 <- polymer3 + flow3

  test_data <- tibble::tibble(sample_id = c("sample1", "sample2", "sample3"))
  test_data$ri <- measure::new_measure_list(
    list(
      measure::new_measure_tbl(location = time, value = signal1),
      measure::new_measure_tbl(location = time, value = signal2),
      measure::new_measure_tbl(location = time, value = signal3)
    )
  )
  test_data
}

# -- Constructor validation tests ----------------------------------------------

test_that("step_sec_flow_marker requires marker_range", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_flow_marker(),
    "marker_range.*required"
  )
})

test_that("step_sec_flow_marker validates marker_range is numeric length 2", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_flow_marker(marker_range = c(18)),
    "marker_range.*length 2"
  )

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_flow_marker(marker_range = c("a", "b")),
    "marker_range.*numeric"
  )
})

test_that("step_sec_flow_marker validates marker_range order", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_flow_marker(marker_range = c(20, 18)),
    "marker_range.*order"
  )
})

test_that("step_sec_flow_marker validates target_volume is single numeric", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_flow_marker(marker_range = c(18, 20), target_volume = c(18, 19)),
    "target_volume.*single numeric"
  )
})

# -- Basic functionality tests -------------------------------------------------

test_that("step_sec_flow_marker can be prepped and baked", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data(flow_marker_position = 19.0)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(
      marker_range = c(18, 20),
      target_volume = 19.0
    ) |>
    recipes::prep()

  result <- recipes::bake(rec, new_data = NULL)

  expect_s3_class(result, "tbl_df")
  expect_true("ri" %in% names(result))
  expect_true("flow_marker_correction" %in% names(result))
})

test_that("step_sec_flow_marker applies correction when flow marker is shifted", {
  skip_if_not_installed("measure")

  # Flow marker at 19.1 instead of target 19.0
  test_data <- create_flow_marker_data(flow_marker_position = 19.1)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(
      marker_range = c(18, 20),
      target_volume = 19.0
    ) |>
    recipes::prep()

  result <- recipes::bake(rec, new_data = NULL)

  # Correction should be approximately 0.1 (allow some tolerance for peak detection)
  expect_equal(result$flow_marker_correction, 0.1, tolerance = 0.1)

  # Check that locations were shifted
  original_locs <- test_data$ri[[1]]$location
  corrected_locs <- result$ri[[1]]$location
  shift <- mean(original_locs - corrected_locs)
  expect_equal(shift, 0.1, tolerance = 0.1)
})

test_that("step_sec_flow_marker applies no correction when marker is at target", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data(flow_marker_position = 19.0)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(
      marker_range = c(18, 20),
      target_volume = 19.0
    ) |>
    recipes::prep()

  result <- recipes::bake(rec, new_data = NULL)

  # Correction should be approximately 0
  expect_equal(result$flow_marker_correction, 0, tolerance = 0.05)
})

test_that("step_sec_flow_marker handles multiple samples", {
  skip_if_not_installed("measure")

  test_data <- create_multi_sample_flow_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(
      marker_range = c(18, 20),
      target_volume = 19.0
    ) |>
    recipes::prep()

  result <- recipes::bake(rec, new_data = NULL)

  # Should have 3 correction values
  expect_length(result$flow_marker_correction, 3)

  # Corrections should reflect the shift from target
  # Sample 1: 19.0 -> 19.0 = ~0
  # Sample 2: 19.1 -> 19.0 = ~0.1
  # Sample 3: 18.9 -> 19.0 = ~-0.1
  expect_equal(result$flow_marker_correction[1], 0, tolerance = 0.05)
  expect_equal(result$flow_marker_correction[2], 0.1, tolerance = 0.05)
  expect_equal(result$flow_marker_correction[3], -0.1, tolerance = 0.05)
})

# -- Auto-detection tests ------------------------------------------------------

test_that("step_sec_flow_marker auto-detects flow marker with second derivative", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data(flow_marker_position = 19.2)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(
      marker_range = c(18, 20),
      target_volume = 19.0,
      auto_detect = TRUE
    ) |>
    recipes::prep()

  result <- recipes::bake(rec, new_data = NULL)

  # Should detect the sharp flow marker peak (allow for peak detection variance)
  expect_equal(result$flow_marker_correction, 0.2, tolerance = 0.15)
})

test_that("step_sec_flow_marker works with auto_detect = FALSE", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data(flow_marker_position = 19.15)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(
      marker_range = c(18, 20),
      target_volume = 19.0,
      auto_detect = FALSE
    ) |>
    recipes::prep()

  result <- recipes::bake(rec, new_data = NULL)

  # Should still find the peak maximum
  expect_equal(result$flow_marker_correction, 0.15, tolerance = 0.1)
})

# -- Detection in noise --------------------------------------------------------

# Marker of height 1 and SD 0.12 mL on the tail of a polymer peak
marker_trace <- function(shift, spacing, noise) {
  volume <- seq(8, 22, by = spacing)
  signal <- exp(-(volume - 19 - shift)^2 / (2 * 0.12^2)) +
    0.8 * exp(-(volume - 14)^2 / (2 * 1.5^2)) +
    rnorm(length(volume), sd = noise)
  data.frame(volume = volume, signal = signal)
}

find_marker <- function(trace, ...) {
  .detect_flow_marker(trace$volume, trace$signal, c(18, 20), ...)
}

test_that("the marker is found in noise at any sampling interval", {
  # 0.005 mL changes molecular weight by about 0.4% on a calibration of 0.3
  # decades per mL. No single trace may be off by more than 0.02 mL.
  withr::local_seed(140)
  for (spacing in c(0.005, 0.02, 0.05, 0.1)) {
    error <- replicate(50, {
      shift <- runif(1, -0.2, 0.2)
      trace <- marker_trace(shift, spacing, noise = 0.01)
      find_marker(trace) - (19 + shift)
    })
    expect_lt(sqrt(mean(error^2)), 0.005)
    expect_lt(max(abs(error)), 0.02)
  }
})

test_that("the marker position does not snap to the sampling grid", {
  trace <- marker_trace(shift = 0.013, spacing = 0.05, noise = 0)
  expect_equal(find_marker(trace), 19.013, tolerance = 1e-4)
})

test_that("the marker is found beside a taller, broader peak", {
  withr::local_seed(140)
  trace <- marker_trace(shift = 0, spacing = 0.02, noise = 0.01)
  trace$signal <- trace$signal +
    1.5 * exp(-(trace$volume - 18.3)^2 / (2 * 0.4^2))

  expect_equal(find_marker(trace), 19, tolerance = 0.02 / 19)
  expect_gt(abs(find_marker(trace, auto_detect = FALSE) - 19), 0.5)
})

test_that("a one-reading spike is not taken for the marker", {
  withr::local_seed(140)
  trace <- marker_trace(shift = 0, spacing = 0.02, noise = 0.01)
  clean <- find_marker(trace)
  spike <- which.min(abs(trace$volume - 18.4))
  trace$signal[spike] <- trace$signal[spike] + 1

  expect_equal(find_marker(trace), clean, tolerance = 1e-4)
})

test_that("the marker position ignores storage order and uneven spacing", {
  withr::local_seed(140)
  trace <- marker_trace(shift = 0.1, spacing = 0.02, noise = 0.01)
  reversed <- trace[rev(seq_len(nrow(trace))), ]
  expect_equal(find_marker(reversed), find_marker(trace))

  volume <- sort(runif(700, 8, 22))
  uneven <- data.frame(
    volume = volume,
    signal = exp(-(volume - 19.1)^2 / (2 * 0.12^2))
  )
  expect_equal(find_marker(uneven), 19.1, tolerance = 0.02 / 19.1)
})

test_that("a trace without a marker is left uncorrected with a warning", {
  withr::local_seed(140)
  volume <- seq(8, 22, by = 0.02)
  test_data <- tibble::tibble(sample_id = "blank")
  test_data$ri <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = volume, value = rnorm(length(volume)))
  ))
  prepped <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(marker_range = c(18, 20), target_volume = 19)

  expect_warning(prepped <- recipes::prep(prepped), "Flow marker not detected")
  result <- recipes::bake(prepped, new_data = NULL)
  expect_equal(result$flow_marker_correction, 0)
  expect_equal(result$ri[[1]]$location, volume)
})

test_that("min_peak_height excludes smaller peaks", {
  trace <- marker_trace(shift = 0, spacing = 0.02, noise = 0)
  expect_equal(find_marker(trace, min_peak_height = 0.5), 19, tolerance = 1e-4)
  expect_identical(find_marker(trace, min_peak_height = 2), NA_real_)
})

# -- store_correction option ---------------------------------------------------

test_that("step_sec_flow_marker respects store_correction = FALSE", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(
      marker_range = c(18, 20),
      target_volume = 19.0,
      store_correction = FALSE
    ) |>
    recipes::prep()

  result <- recipes::bake(rec, new_data = NULL)

  expect_false("flow_marker_correction" %in% names(result))
})

# -- tidy method ---------------------------------------------------------------

test_that("tidy method returns expected columns", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(
      marker_range = c(18, 20),
      target_volume = 19.0
    ) |>
    recipes::prep()

  tidy_result <- recipes::tidy(rec, number = 1)

  expect_true("marker_range_min" %in% names(tidy_result))
  expect_true("marker_range_max" %in% names(tidy_result))
  expect_true("target_volume" %in% names(tidy_result))
  expect_true("auto_detect" %in% names(tidy_result))
  expect_equal(tidy_result$marker_range_min, 18)
  expect_equal(tidy_result$marker_range_max, 20)
  expect_equal(tidy_result$target_volume, 19.0)
})

test_that("a peak outside marker_range is never the marker", {
  volume <- seq(8, 22, by = 0.02)
  peak <- function(center, height = 1) {
    height * exp(-(volume - center)^2 / (2 * 0.12^2))
  }
  detect <- function(value) .detect_flow_marker(volume, value, c(18, 20))

  # The side of each of these peaks reaches into the range
  expect_equal(detect(peak(17.9)), NA_real_)
  expect_equal(detect(peak(20.08)), NA_real_)

  # It does not hide a marker inside the range, even a smaller one
  expect_equal(detect(peak(17.9) + peak(19, 0.5)), 19, tolerance = 1e-6)
  expect_equal(detect(peak(18.05)), 18.05, tolerance = 1e-6)
})

# -- print method --------------------------------------------------------------

test_that("a trace cropped close to the marker still gives its position", {
  detect <- function(reach, noise = 0) {
    volume <- seq(19 - reach, 19 + reach, by = 0.02)
    signal <- exp(-(volume - 19.1)^2 / (2 * 0.12^2)) +
      stats::rnorm(length(volume), sd = noise)
    .detect_flow_marker(volume, signal, marker_range = c(18, 20))
  }

  # The shortest trace ends 3.3 standard deviations from the marker
  expect_equal(detect(0.4), 19.1, tolerance = 1e-6)
  expect_equal(detect(0.6), 19.1, tolerance = 1e-6)

  withr::local_seed(1)
  noisy <- replicate(50, detect(0.6, noise = 0.01))
  expect_false(anyNA(noisy))
  expect_lt(max(abs(noisy - 19.1)), 0.05)
})

test_that("a baseline hump in a cropped trace is not taken for the marker", {
  volume <- seq(18, 20, by = 0.02)
  edge_of_hump <- exp(-(volume - 20)^2 / (2 * 0.5^2))
  wide_hump <- exp(-(volume - 19)^2 / (2 * 0.8^2))

  expect_true(is.na(.detect_flow_marker(volume, edge_of_hump, c(18, 20))))
  expect_true(is.na(.detect_flow_marker(volume, wide_hump, c(18, 20))))
})

test_that("print method works for trained and untrained steps", {
  skip_if_not_installed("measure")

  test_data <- create_flow_marker_data()

  # Untrained
  rec_untrained <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(marker_range = c(18, 20))

  expect_output(print(rec_untrained$steps[[1]]), "flow marker")

  # Trained
  rec_trained <- recipes::prep(rec_untrained)
  expect_output(print(rec_trained$steps[[1]]), "flow marker")
})

# -- Use with later steps ------------------------------------------------------

test_that("step_sec_flow_marker keeps measure columns usable by later steps", {
  test_data <- create_multi_sample_flow_data()
  test_data$uv <- test_data$ri

  corrected <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(marker_range = c(18, 20), target_volume = 19) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  expect_s3_class(corrected$ri, "measure_list")
  expect_s3_class(corrected$uv, "measure_list")
  expect_equal(measure::find_measure_cols(corrected), c("ri", "uv"))
})

test_that("calibration after step_sec_flow_marker uses the corrected volumes", {
  test_data <- create_flow_marker_data(flow_marker_position = 19.1)
  # A line, so the expected molecular weights can be written down directly
  log_mw_at <- function(volume) 9 - 0.3 * volume
  standards <- data.frame(retention = seq(8, 22, by = 2))
  standards$log_mw <- log_mw_at(standards$retention)

  result <- recipes::recipe(~., data = test_data) |>
    step_sec_flow_marker(marker_range = c(18, 20), target_volume = 19) |>
    step_sec_conventional_cal(
      standards = standards,
      fit_type = "linear",
      extrapolation = "none"
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL) |>
    suppressWarnings()

  volume <- test_data$ri[[1]]$location - 0.1
  inside <- volume >= 8.1 & volume <= 21.8
  expect_equal(
    unname(result$mw[[1]]$value[inside]),
    log_mw_at(volume[inside]),
    tolerance = 1e-6
  )
})
