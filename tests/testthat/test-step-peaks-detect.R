# ==============================================================================
# Tests for step_sec_peaks_detect
# ==============================================================================

# Helper to create test data with measure columns containing peaks
create_test_sec_peaks_data <- function() {
  # Create SEC-like chromatogram with 2-3 peaks
  time <- seq(10, 25, by = 0.05)
  # Three Gaussian peaks
  peak1 <- 100 * dnorm(time, mean = 13, sd = 0.8)
  peak2 <- 150 * dnorm(time, mean = 16, sd = 1.0)
  peak3 <- 50 * dnorm(time, mean = 20, sd = 0.6)
  signal <- peak1 + peak2 + peak3 + rnorm(length(time), sd = 1)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = time, value = signal))
  )
  test_data
}

# Helper to create flat signal (no peaks)
create_flat_signal_data <- function() {
  time <- seq(10, 25, by = 0.05)
  signal <- rep(10, length(time)) + rnorm(length(time), sd = 0.1)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = time, value = signal))
  )
  test_data
}

# -- Constructor validation tests ----------------------------------------------

test_that("step_sec_peaks_detect validates algorithm parameter", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_peaks_data()

  # Only finderskeepers is supported
  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_peaks_detect(algorithm = "prominence"),
    "finderskeepers.*supported"
  )
})

test_that("step_sec_peaks_detect validates min_height parameter", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_peaks_data()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_peaks_detect(min_height = -1),
    "min_height.*non-negative"
  )
})

test_that("step_sec_peaks_detect validates loess_span parameter", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_peaks_data()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_peaks_detect(loess_span = 1.5),
    "loess_span.*between 0 and 1"
  )

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_peaks_detect(loess_span = 0),
    "loess_span.*between 0 and 1"
  )
})

test_that("step_sec_peaks_detect validates ist_points parameter", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_peaks_data()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_peaks_detect(ist_points = 5),
    "ist_points.*at least 10"
  )
})

# -- Prep and bake tests -------------------------------------------------------

test_that("step_sec_peaks_detect can prep with finderskeepers", {
  skip_if_not_installed("measure")
  skip_if_not_installed("changepoint")

  test_data <- create_test_sec_peaks_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_peaks_detect(
      algorithm = "finderskeepers",
      min_height = 5,
      loess_span = 0.1 # Larger span for test data
    )

  # Suppress LOESS warnings about near-singularities
  prepped <- suppressWarnings(recipes::prep(rec))
  expect_s3_class(prepped, "recipe")
})

test_that("step_sec_peaks_detect bake creates .peaks column", {
  skip_if_not_installed("measure")
  skip_if_not_installed("changepoint")

  test_data <- create_test_sec_peaks_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_peaks_detect(
      algorithm = "finderskeepers",
      min_height = 5,
      loess_span = 0.1
    )

  result <- suppressWarnings(
    recipes::prep(rec) |>
      recipes::bake(new_data = NULL)
  )

  expect_true(".peaks" %in% names(result))
  expect_true(measure::is_peaks_list(result$.peaks))
})

test_that("step_sec_peaks_detect detects multiple peaks", {
  skip_if_not_installed("measure")
  skip_if_not_installed("changepoint")

  test_data <- create_test_sec_peaks_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_peaks_detect(
      algorithm = "finderskeepers",
      min_height = 3,
      loess_span = 0.1
    )

  result <- suppressWarnings(
    recipes::prep(rec) |>
      recipes::bake(new_data = NULL)
  )

  peaks <- result$.peaks[[1]]
  # Should detect 2-3 peaks in our test data
  expect_gte(nrow(peaks), 2)
  expect_lte(nrow(peaks), 5)
})

test_that("step_sec_peaks_detect returns empty peaks_tbl for flat signal", {
  skip_if_not_installed("measure")
  skip_if_not_installed("changepoint")

  test_data <- create_flat_signal_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_peaks_detect(
      algorithm = "finderskeepers",
      min_height = 5,
      loess_span = 0.1
    )

  result <- suppressWarnings(
    recipes::prep(rec) |>
      recipes::bake(new_data = NULL)
  )

  peaks <- result$.peaks[[1]]
  expect_equal(nrow(peaks), 0)
})

# -- Peak output structure tests -----------------------------------------------

test_that("step_sec_peaks_detect output has correct columns", {
  skip_if_not_installed("measure")
  skip_if_not_installed("changepoint")

  test_data <- create_test_sec_peaks_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_peaks_detect(
      algorithm = "finderskeepers",
      min_height = 3,
      loess_span = 0.1
    )

  result <- suppressWarnings(
    recipes::prep(rec) |>
      recipes::bake(new_data = NULL)
  )

  peaks <- result$.peaks[[1]]
  expected_cols <- c(
    "peak_id",
    "location",
    "height",
    "left_base",
    "right_base",
    "area"
  )
  expect_true(all(expected_cols %in% names(peaks)))
})

test_that("step_sec_peaks_detect peak locations are within data range", {
  skip_if_not_installed("measure")
  skip_if_not_installed("changepoint")

  test_data <- create_test_sec_peaks_data()
  input_location <- test_data$ri[[1]]$location

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_peaks_detect(
      algorithm = "finderskeepers",
      min_height = 3,
      loess_span = 0.1
    )

  result <- suppressWarnings(
    recipes::prep(rec) |>
      recipes::bake(new_data = NULL)
  )

  peaks <- result$.peaks[[1]]
  if (nrow(peaks) > 0) {
    expect_true(all(peaks$location >= min(input_location)))
    expect_true(all(peaks$location <= max(input_location)))
  }
})

# -- Tidy method tests ---------------------------------------------------------

test_that("tidy.step_sec_peaks_detect returns expected tibble", {
  skip_if_not_installed("measure")
  skip_if_not_installed("changepoint")

  test_data <- create_test_sec_peaks_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_peaks_detect(
      algorithm = "finderskeepers",
      min_height = 5,
      loess_span = 0.1
    )

  # Before prep
  tidy_result <- recipes::tidy(rec, number = 1)
  expect_s3_class(tidy_result, "tbl_df")
  expect_true("algorithm" %in% names(tidy_result))
  expect_equal(tidy_result$algorithm, "finderskeepers")

  # After prep
  prepped <- suppressWarnings(recipes::prep(rec))
  tidy_prepped <- recipes::tidy(prepped, number = 1)
  expect_s3_class(tidy_prepped, "tbl_df")
  expect_equal(tidy_prepped$algorithm, "finderskeepers")
})

# -- Print method tests --------------------------------------------------------

test_that("print.step_sec_peaks_detect works", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_peaks_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_peaks_detect(algorithm = "finderskeepers")

  expect_output(print(rec), "finderskeepers")
})

# -- required_pkgs tests -------------------------------------------------------

test_that("required_pkgs.step_sec_peaks_detect lists changepoint for finderskeepers", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_peaks_data()

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_peaks_detect(algorithm = "finderskeepers")

  pkgs <- recipes::required_pkgs(rec)
  expect_true("changepoint" %in% pkgs)
})

# -- Noise, drift and small peaks ----------------------------------------------

detect_peaks <- function(location, value, min_height) {
  suppressMessages(
    .detect_peaks_finderskeepers(
      location,
      value,
      min_height = min_height
    )
  )
}

test_that("step_sec_peaks_detect finds the peak of every bundled standard", {
  skip_if_not_installed("changepoint")

  standards <- sec_triple_detect[
    sec_triple_detect$sample_type == "standard",
  ]
  result <- suppressMessages(
    recipes::recipe(ri_signal + elution_time ~ sample_id, data = standards) |>
      recipes::update_role(sample_id, new_role = "id") |>
      measure::step_measure_input_long(
        ri_signal,
        location = dplyr::vars(elution_time),
        col_name = "ri"
      ) |>
      step_sec_baseline() |>
      step_sec_peaks_detect(min_height = 0.01) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  )

  expect_equal(vapply(result$.peaks, nrow, integer(1)), rep(1L, nrow(result)))
  apex <- vapply(result$ri, function(m) m$location[which.max(m$value)], 1)
  found <- vapply(result$.peaks, function(p) p$location[1], 1)
  expect_equal(found, apex, tolerance = 0.05 / 12)
})

test_that("step_sec_peaks_detect does not let noise split or hide a peak", {
  skip_if_not_installed("changepoint")

  x <- seq(5, 20, length.out = 2000)
  y <- exp(-(x - 13)^2 / (2 * 0.8^2))
  for (noise in c(0.001, 0.02, 0.05)) {
    signal <- y + withr::with_seed(1, rnorm(length(x), sd = noise))
    peaks <- detect_peaks(x, signal, min_height = 0.1)
    expect_equal(nrow(peaks), 1)
    expect_lt(abs(peaks$location - 13), 0.3)
    inside <- x >= peaks$left_base & x <= peaks$right_base
    expect_gt(sum(y[inside]) / sum(y), 0.95)
  }
})

test_that("step_sec_peaks_detect keeps real peaks apart in a noisy signal", {
  skip_if_not_installed("changepoint")

  x <- seq(5, 20, length.out = 2000)
  y <- exp(-(x - 12)^2 / (2 * 0.3^2)) + 0.5 * exp(-(x - 13.5)^2 / (2 * 0.3^2))
  signal <- y + withr::with_seed(1, rnorm(length(x), sd = 0.02))
  peaks <- detect_peaks(x, signal, min_height = 0.1)
  expect_equal(peaks$location, c(12, 13.5), tolerance = 0.01)

  # A small peak with a signal-to-noise ratio of 5
  y <- exp(-(x - 12)^2 / (2 * 0.2^2)) + 0.01 * exp(-(x - 15)^2 / (2 * 0.2^2))
  signal <- y + withr::with_seed(1, rnorm(length(x), sd = 0.002))
  peaks <- detect_peaks(x, signal, min_height = 0.003)
  expect_equal(peaks$location, c(12, 15), tolerance = 0.02)
})

test_that("step_sec_peaks_detect ends a peak where slow drift takes over", {
  skip_if_not_installed("changepoint")

  x <- seq(5, 20, length.out = 2000)
  y <- exp(-(x - 13)^2 / (2 * 0.15^2)) + 0.03 * sin(pi * (x - 5) / 15)
  signal <- y + withr::with_seed(1, rnorm(length(x), sd = 0.01))
  peaks <- detect_peaks(x, signal, min_height = 0.02)
  expect_equal(nrow(peaks), 1)
  expect_gt(peaks$left_base, 13 - 6 * 0.15)
  expect_lt(peaks$left_base, 13 - 2 * 0.15)
  expect_lt(peaks$right_base, 13 + 6 * 0.15)
  expect_gt(peaks$right_base, 13 + 2 * 0.15)
})

test_that("step_sec_peaks_detect does not take a baseline below zero for noise", {
  skip_if_not_installed("changepoint")

  x <- seq(5, 20, length.out = 2000)
  peak <- exp(-(x - 13)^2 / (2 * 0.4^2))
  noise <- withr::with_seed(1, rnorm(length(x), sd = 0.005))
  for (baseline in list(-0.02 * (x - 5), rep(-2, length(x)))) {
    peaks <- detect_peaks(x, peak + baseline + noise, min_height = 0.1)
    expect_equal(nrow(peaks), 1)
    expect_equal(peaks$location, 13, tolerance = 0.01)
  }
})

test_that("step_sec_peaks_detect keeps a clipped or digitized peak whole", {
  skip_if_not_installed("changepoint")

  x <- seq(5, 20, length.out = 2000)
  y <- exp(-(x - 13)^2 / (2 * 0.4^2))
  for (signal in list(pmin(y, 0.7), round(y * 50) / 50)) {
    peaks <- detect_peaks(x, signal, min_height = 0.1)
    expect_equal(nrow(peaks), 1)
    expect_lt(peaks$left_base, 12.2)
    expect_gt(peaks$right_base, 13.8)
  }
})

test_that("step_sec_peaks_detect says when min_height removes every peak", {
  skip_if_not_installed("changepoint")

  x <- seq(5, 20, length.out = 2000)
  noise <- withr::with_seed(1, rnorm(length(x), sd = 0.001))
  y <- 0.2 * exp(-(x - 13)^2 / (2 * 0.3^2))

  expect_warning(
    peaks <- detect_peaks(x, y + noise, min_height = 1),
    "No peak is higher than `min_height`"
  )
  expect_equal(nrow(peaks), 0)
  # Noise alone is not worth a warning
  expect_no_warning(peaks <- detect_peaks(x, noise, min_height = 1))
  expect_equal(nrow(peaks), 0)
})

test_that("step_sec_peaks_detect hides only the harmless LOESS warning", {
  skip_if_not_installed("changepoint")

  # These lengths make stats::loess() warn about its k-d tree
  for (n in c(701, 1000)) {
    x <- seq(5, 20, length.out = n)
    y <- exp(-(x - 13)^2 / (2 * 0.3^2))
    expect_warning(stats::loess(y ~ x, span = 0.01), "ncmax")
    expect_no_warning(peaks <- detect_peaks(x, y, min_height = 0.1))
    expect_equal(nrow(peaks), 1)
  }

  # Too few points to smooth is still worth a warning
  x <- seq(5, 20, length.out = 60)
  y <- exp(-(x - 13)^2 / (2 * 1^2))
  expect_warning(detect_peaks(x, y, min_height = 0.1), "LOESS fitting failed")
})
