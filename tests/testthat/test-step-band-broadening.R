# ==============================================================================
# Tests for step_sec_band_broadening
# ==============================================================================

# -- Helper functions (must be defined first) ----------------------------------

.test_estimate_fwhm <- function(x, y) {
  y <- y - min(y, na.rm = TRUE)
  max_val <- max(y, na.rm = TRUE)
  half_max <- max_val / 2
  max_idx <- which.max(y)

  left_x <- x[1]
  right_x <- x[length(x)]

  for (i in seq(max_idx, 1)) {
    if (y[i] < half_max) {
      left_x <- x[i]
      break
    }
  }

  for (i in seq(max_idx, length(y))) {
    if (y[i] < half_max) {
      right_x <- x[i]
      break
    }
  }

  abs(right_x - left_x)
}

# Helper to create test data with a broadened peak
create_broadened_peak_data <- function(
  true_sigma = 0.3,
  broadening_sigma = 0.1,
  n_points = 200
) {
  time <- seq(5, 20, length.out = n_points)

  # Broadening a Gaussian by a Gaussian adds their variances
  true_peak <- dnorm(time, mean = 12, sd = true_sigma)
  broadened <- dnorm(
    time,
    mean = 12,
    sd = sqrt(true_sigma^2 + broadening_sigma^2)
  )

  list(
    time = time,
    true_peak = true_peak,
    broadened = broadened,
    broadening_sigma = broadening_sigma
  )
}

# Helper to create test SEC data tibble
create_test_sec_data <- function(peak_data) {
  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(
      measure::new_measure_tbl(
        location = peak_data$time,
        value = peak_data$broadened
      )
    )
  )
  test_data
}

# -- Constructor validation tests ----------------------------------------------

test_that("step_sec_band_broadening requires sigma or calibration_peak", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_band_broadening(),
    "sigma.*calibration_peak"
  )
})

test_that("step_sec_band_broadening validates sigma is positive", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_band_broadening(sigma = -0.1),
    "positive"
  )

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_band_broadening(sigma = 0),
    "positive"
  )
})

test_that("step_sec_band_broadening validates damping is between 0 and 1", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_band_broadening(sigma = 0.1, damping = 0),
    "damping"
  )

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_band_broadening(sigma = 0.1, damping = 1.5),
    "damping"
  )
})

test_that("step_sec_band_broadening validates iterations is positive", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_band_broadening(sigma = 0.1, iterations = 0),
    "iterations"
  )
})

# -- Prep tests ----------------------------------------------------------------

test_that("step_sec_band_broadening preps with explicit sigma", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 0.1, method = "tung")

  prepped <- recipes::prep(rec)

  expect_true(prepped$steps[[1]]$trained)
  expect_equal(prepped$steps[[1]]$estimated_sigma, 0.1)
})

test_that("step_sec_band_broadening preps with calibration_peak", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  # Create a narrow standard peak for calibration
  narrow_peak <- measure::new_measure_tbl(
    location = seq(10, 14, length.out = 100),
    value = dnorm(seq(10, 14, length.out = 100), mean = 12, sd = 0.15)
  )

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(calibration_peak = narrow_peak, method = "tung")

  expect_message(
    prepped <- recipes::prep(rec),
    "sigma"
  )

  expect_true(prepped$steps[[1]]$trained)
  expect_true(!is.null(prepped$steps[[1]]$estimated_sigma))
  expect_true(prepped$steps[[1]]$estimated_sigma > 0)
})

test_that("step_sec_band_broadening warns for large sigma", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data(true_sigma = 0.3)
  test_data <- create_test_sec_data(peak_data)

  # Sigma larger than 50% of peak width should warn
  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 2.0, method = "tung")

  expect_warning(
    expect_warning(
      recipes::prep(rec),
      "50%"
    ),
    "Clipped negative values"
  )
})

# -- Bake tests ----------------------------------------------------------------

test_that("step_sec_band_broadening applies Tung correction", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  prepped <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 0.1, method = "tung") |>
    recipes::prep()
  corrected <- recipes::bake(prepped, new_data = NULL)$ri[[1]]$value

  # Broadening took 5% off the peak height, and the correction puts it back
  expect_lt(max(peak_data$broadened) / max(peak_data$true_peak), 0.95)
  expect_equal(max(corrected), max(peak_data$true_peak), tolerance = 0.01)
})

test_that("step_sec_band_broadening preserves area", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 0.1, method = "tung")

  prepped <- recipes::prep(rec)
  result <- recipes::bake(prepped, new_data = NULL)

  original_area <- sum(peak_data$broadened, na.rm = TRUE)
  corrected_area <- sum(result$ri[[1]]$value, na.rm = TRUE)

  # Area should be preserved (within tolerance)
  expect_equal(corrected_area, original_area, tolerance = 0.01)
})

test_that("step_sec_band_broadening produces non-negative values", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 0.1, method = "tung")

  prepped <- recipes::prep(rec)
  result <- recipes::bake(prepped, new_data = NULL)

  corrected_values <- result$ri[[1]]$value
  expect_true(all(corrected_values >= 0))
})

test_that("step_sec_band_broadening works with EMG method", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(
      sigma = 0.1,
      tau = 0.05,
      method = "emg",
      iterations = 3
    )

  prepped <- recipes::prep(rec)
  result <- recipes::bake(prepped, new_data = NULL)

  expect_s3_class(result, "tbl_df")
  expect_true("ri" %in% names(result))
})

# -- Known-answer tests for Tung's method --------------------------------------

# Gaussian spreading adds its variance to that of the peak, so a peak with
# variance 0.64 broadened with sigma = 0.3 has variance 0.64 + 0.09 = 0.73.
broadened_peak <- function(volume) dnorm(volume, mean = 10, sd = sqrt(0.73))

peak_variance <- function(volume, signal) {
  weight <- signal / sum(signal)
  center <- sum(weight * volume)
  sum(weight * (volume - center)^2)
}

test_that("step_sec_band_broadening removes the instrumental variance", {
  # The window ends where the signal is negligible and nothing is clipped
  volume <- seq(6.5, 13.5, by = 0.01)
  data <- tibble::tibble(sample_id = "known")
  data$ri <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = volume, value = broadened_peak(volume))
  ))

  corrected <- recipes::recipe(~., data = data) |>
    step_sec_band_broadening(sigma = 0.3) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  expect_equal(
    peak_variance(volume, corrected$ri[[1]]$value),
    0.64,
    tolerance = 2e-3
  )
})

test_that("Tung's correction removes the set share of the variance", {
  for (spacing in c(0.01, 0.1)) {
    volume <- seq(0, 20, by = spacing)
    for (damping in c(1, 0.5)) {
      for (iterations in c(1, 2, 5, 20)) {
        corrected <- .tung_correction(
          broadened_peak(volume),
          sigma = 0.3,
          dx = spacing,
          iterations = iterations,
          damping = damping
        )
        expect_equal(
          peak_variance(volume, corrected),
          0.73 - 0.09 * (1 - (1 - damping)^iterations),
          tolerance = 1e-5
        )
      }
    }
  }
})

test_that("further passes of Tung's method approach the true peak", {
  volume <- seq(0, 20, by = 0.01)
  truth <- dnorm(volume, mean = 10, sd = 0.8)
  largest_error <- function(iterations) {
    corrected <- .tung_correction(
      broadened_peak(volume),
      sigma = 0.3,
      dx = 0.01,
      iterations = iterations,
      damping = 1
    )
    max(abs(corrected - truth)) / max(truth)
  }

  errors <- vapply(c(1, 2, 5, 20), largest_error, numeric(1))

  expect_true(all(diff(errors) < 0))
  expect_lt(errors[1], 0.01)
  expect_lt(errors[4], 1e-5)
})

test_that("broadening leaves a constant offset alone", {
  expect_equal(.gaussian_broaden(rep(2, 50), sigma = 0.3, dx = 0.1), rep(2, 50))
})

test_that("default damping depends on the correction that runs", {
  expect_equal(.default_damping("tung", sigma = 0.1, tau = NULL), 1)
  expect_equal(.default_damping("emg", sigma = 0.1, tau = 0.05), 0.5)
  # Without a usable tau the EMG method falls back to Tung's
  expect_equal(.default_damping("emg", sigma = 0.1, tau = NULL), 1)
  expect_equal(.default_damping("emg", sigma = 0.1, tau = 0.005), 1)
})

test_that("tidy reports the damping that was used", {
  test_data <- create_test_sec_data(create_broadened_peak_data())
  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 0.1, method = "emg", tau = 0.05)

  expect_equal(recipes::tidy(rec, number = 1)$damping, NA_real_)
  expect_equal(recipes::tidy(recipes::prep(rec), number = 1)$damping, 0.5)
})

# -- estimate_sigma tests ------------------------------------------------------

test_that("estimate_sigma works with Gaussian fit method", {
  x <- seq(0, 10, length.out = 100)

  # An exact peak converges for any detector unit
  for (height in c(1e-6, 1, 1e6)) {
    peak <- data.frame(location = x, value = height * dnorm(x, 5, 0.5))
    expect_no_warning(result <- estimate_sigma(peak, method = "gaussian"))

    expect_named(result, c("sigma", "tau", "fwhm", "asymmetry", "method"))
    expect_equal(result$sigma, 0.5)
    expect_equal(result$method, "gaussian")
  }
})

test_that("estimate_sigma reports the method it fell back to", {
  # An exponential decay has no Gaussian maximum, so the fit does not converge
  x <- seq(0, 10, length.out = 100)
  peak <- data.frame(location = x, value = exp(-x))

  expect_warning(
    result <- estimate_sigma(peak, method = "gaussian"),
    "Gaussian fit failed; using FWHM method instead"
  )

  expect_equal(result$method, "fwhm")
  expect_equal(result$sigma, result$fwhm / 2.355)
})

test_that("estimate_sigma works with FWHM method", {
  x <- seq(0, 10, length.out = 100)
  y <- dnorm(x, mean = 5, sd = 0.5)

  peak <- data.frame(location = x, value = y)

  result <- estimate_sigma(peak, method = "fwhm")

  expect_true(is.list(result))
  expect_equal(result$sigma, 0.5, tolerance = 0.1)
})

test_that("estimate_sigma works with moments method", {
  x <- seq(0, 10, length.out = 100)
  y <- dnorm(x, mean = 5, sd = 0.5)

  peak <- data.frame(location = x, value = y)

  result <- estimate_sigma(peak, method = "moments")

  expect_true(is.list(result))
  expect_equal(result$sigma, 0.5, tolerance = 0.15)
})

test_that("estimate_sigma detects asymmetric peaks", {
  # Create an asymmetric (tailed) peak using EMG-like shape
  x <- seq(0, 15, length.out = 300)
  # Gaussian + strong exponential tail (only on right side)
  gaussian <- dnorm(x, mean = 5, sd = 0.4)
  tail_contrib <- ifelse(x > 5, exp(-(x - 5) / 1.5), 0)
  y <- gaussian + 0.3 * tail_contrib * gaussian[which.max(gaussian)]
  y <- y / max(y)

  peak <- data.frame(location = x, value = y)

  result <- estimate_sigma(peak, method = "fwhm")

  # Asymmetry should be > 1 for tailed peak (right side wider)
  expect_gt(result$asymmetry, 1.0)
})

test_that("estimate_sigma validates input", {
  expect_error(
    estimate_sigma(c(1, 2, 3)),
    "measure_tbl|data frame"
  )

  expect_error(
    estimate_sigma(data.frame(x = 1:5, y = 1:5)),
    "location.*value"
  )

  expect_error(
    estimate_sigma(data.frame(location = 1:3, value = 1:3)),
    "at least 5"
  )
})

# -- Print and tidy methods ----------------------------------------------------

test_that("step_sec_band_broadening print method works", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 0.1, method = "tung")

  expect_output(print(rec), "band broadening")
  expect_output(print(rec), "tung")

  prepped <- recipes::prep(rec)
  expect_output(print(prepped), "sigma")
})

test_that("step_sec_band_broadening tidy method returns expected structure", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 0.1, method = "tung", damping = 0.6)

  prepped <- recipes::prep(rec)
  tidy_result <- recipes::tidy(prepped, number = 1)

  expect_s3_class(tidy_result, "tbl_df")
  expect_true("method" %in% names(tidy_result))
  expect_true("sigma" %in% names(tidy_result))
  expect_true("damping" %in% names(tidy_result))
  expect_true("iterations" %in% names(tidy_result))
  expect_true("id" %in% names(tidy_result))

  expect_equal(tidy_result$method, "tung")
  expect_equal(tidy_result$sigma, 0.1)
  expect_equal(tidy_result$damping, 0.6)
})

# -- Edge case tests ----------------------------------------------------------

test_that("step_sec_band_broadening reduces peak width (sharpening)", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data(n_points = 15001)
  test_data <- create_test_sec_data(peak_data)

  prepped <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 0.1, method = "tung") |>
    recipes::prep()
  corrected <- recipes::bake(prepped, new_data = NULL)$ri[[1]]$value

  true_fwhm <- .test_estimate_fwhm(peak_data$time, peak_data$true_peak)
  original_fwhm <- .test_estimate_fwhm(peak_data$time, peak_data$broadened)
  corrected_fwhm <- .test_estimate_fwhm(peak_data$time, corrected)

  expect_gt(original_fwhm / true_fwhm, 1.05)
  expect_equal(corrected_fwhm, true_fwhm, tolerance = 0.01)
})

test_that("clipping is reported by area, not by number of points", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  correct <- function(signal) {
    peak_data$broadened <- signal
    prepped <- recipes::recipe(~., data = create_test_sec_data(peak_data)) |>
      step_sec_band_broadening(sigma = 0.1) |>
      recipes::prep()
    recipes::bake(prepped, new_data = NULL)$ri[[1]]$value
  }

  # Most points of an exact peak sit in tails that fall just below zero
  expect_no_warning(corrected <- correct(peak_data$broadened))
  expect_gt(mean(corrected == 0), 0.5)

  # Noise of 1% of the peak height leaves real area below zero. Clipping it adds
  # that much to the total.
  set.seed(1)
  noisy <- peak_data$broadened +
    rnorm(200, sd = 0.01 * max(peak_data$broadened))
  expect_warning(
    corrected <- correct(noisy),
    "Clipped negative values equal to 19% of the peak area"
  )
  expect_equal(sum(corrected) / sum(noisy), 1.19, tolerance = 0.005)
})

test_that("step_sec_band_broadening handles short chromatograms gracefully", {
  skip_if_not_installed("measure")

  # Create very short chromatogram (< 10 points)
  time <- seq(10, 12, length.out = 8)
  signal <- dnorm(time, mean = 11, sd = 0.3)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = time, value = signal))
  )

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_band_broadening(sigma = 0.1, method = "tung")

  # Should warn about short chromatogram during prep (baking happens during prep)
  expect_warning(
    prepped <- recipes::prep(rec),
    "fewer than 10"
  )

  result <- recipes::bake(prepped, new_data = NULL)

  # Values should be unchanged
  expect_equal(result$ri[[1]]$value, signal)
})

test_that("step_sec_band_broadening validates tau parameter", {
  skip_if_not_installed("measure")

  peak_data <- create_broadened_peak_data()
  test_data <- create_test_sec_data(peak_data)

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_band_broadening(sigma = 0.1, tau = -0.1),
    "positive"
  )

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_band_broadening(sigma = 0.1, tau = 0),
    "positive"
  )
})
