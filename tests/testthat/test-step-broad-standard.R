# ==============================================================================
# Tests for step_sec_broad_standard
# ==============================================================================

# Helper to create test data with measure columns
create_test_sec_data <- function() {
  time <- seq(10, 20, by = 0.1)
  signal <- dnorm(time, mean = 15, sd = 1.5)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = time, value = signal))
  )
  test_data
}

# Helper to create a broad standard chromatogram
# This simulates a polydisperse polymer with known Mn and Mw
create_broad_standard <- function(mn = 50000, mw = 150000) {
  # Generate a broad distribution
  # Use a log-normal distribution centered appropriately
  dispersity <- mw / mn

  # Wide enough to hold both tails of the peak
  time <- seq(6, 24, by = 0.05)

  # Peak position should be related to Mw
  # For typical SEC: higher MW elutes earlier
  # Center around 14-16 min range
  peak_time <- 15

  # Width relates to dispersity - broader dispersity = wider peak
  sd_time <- 0.5 + 0.5 * (dispersity - 1)

  # Create asymmetric peak (typical for broad polymers)
  signal <- dnorm(time, mean = peak_time, sd = sd_time)

  # Add slight tail
  signal <- signal + 0.3 * dnorm(time, mean = peak_time + 1, sd = sd_time * 1.2)

  # Normalize

  signal <- signal / max(signal)

  data.frame(
    time = time,
    signal = signal
  )
}

# -- Constructor validation tests ----------------------------------------------

test_that("step_sec_broad_standard requires broad_standard", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(known_mn = 50000, known_mw = 150000),
    "broad_standard.*required"
  )
})

test_that("step_sec_broad_standard requires known_mn and known_mw", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(broad_standard = broad_std, known_mw = 150000),
    "known_mn.*known_mw.*required"
  )

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(broad_standard = broad_std, known_mn = 50000),
    "known_mn.*known_mw.*required"
  )
})

test_that("step_sec_broad_standard validates broad_standard is a data frame", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(
        broad_standard = c(1, 2, 3),
        known_mn = 50000,
        known_mw = 150000
      ),
    "must be a data frame"
  )
})

test_that("step_sec_broad_standard validates broad_standard has location column", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()

  bad_standard <- data.frame(
    x = seq(10, 20, by = 0.1),
    signal = dnorm(seq(10, 20, by = 0.1), mean = 15, sd = 1.5)
  )

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(
        broad_standard = bad_standard,
        known_mn = 50000,
        known_mw = 150000
      ),
    "location column"
  )
})

test_that("step_sec_broad_standard validates broad_standard has signal column", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()

  bad_standard <- data.frame(
    time = seq(10, 20, by = 0.1),
    y = dnorm(seq(10, 20, by = 0.1), mean = 15, sd = 1.5)
  )

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(
        broad_standard = bad_standard,
        known_mn = 50000,
        known_mw = 150000
      ),
    "signal column"
  )
})

test_that("step_sec_broad_standard validates known_mn is positive", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(
        broad_standard = broad_std,
        known_mn = -50000,
        known_mw = 150000
      ),
    "positive number"
  )
})

test_that("step_sec_broad_standard validates known_mw >= known_mn", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard()

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(
        broad_standard = broad_std,
        known_mn = 150000,
        known_mw = 50000
      ),
    "greater than or equal"
  )
})

# -- Prep tests ----------------------------------------------------------------

test_that("step_sec_broad_standard fits calibration during prep", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      fit_type = "linear",
      extrapolation = "none"
    )

  suppressWarnings(prepped <- recipes::prep(rec))

  step <- prepped$steps[[1]]
  expect_true(step$trained)
  expect_true(!is.null(step$calibration_coefficients))
  expect_true(!is.null(step$calibration_range))
  expect_true(!is.null(step$calibration_diagnostics))

  # Check coefficient names
  coefs <- step$calibration_coefficients
  expect_true("intercept" %in% names(coefs))
  expect_true("slope" %in% names(coefs))

  # Slope should be negative (higher MW elutes first)
  expect_true(coefs["slope"] < 0)
})

test_that("step_sec_broad_standard produces reasonable diagnostics", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      extrapolation = "none"
    )

  suppressWarnings(prepped <- recipes::prep(rec))

  diag <- prepped$steps[[1]]$calibration_diagnostics

  # Check that calculated values are close to known values
  # Allow some tolerance since this is an optimization
  expect_true(abs(diag$mn_error_pct) < 10) # Within 10%
  expect_true(abs(diag$mw_error_pct) < 10)
  expect_true(abs(diag$dispersity_error_pct) < 10)

  # Check diagnostics structure
  expect_true(!is.null(diag$known_mn))
  expect_true(!is.null(diag$known_mw))
  expect_true(!is.null(diag$known_dispersity))
  expect_true(!is.null(diag$calculated_mn))
  expect_true(!is.null(diag$calculated_mw))
  expect_true(!is.null(diag$calculated_dispersity))
  expect_equal(diag$known_dispersity, 150000 / 50000) # 3.0
})

test_that("a narrow peak with a high dispersity is matched", {
  # A line can match any two averages. The slope is from a root finder, because
  # the dispersity depends on the slope alone.
  time <- seq(14.5, 15.5, by = 0.01)
  signal <- dnorm(time, mean = 15, sd = 0.1)

  expect_no_warning(
    fit <- .fit_hamielec(time, signal, 10000, 500000, c(14.5, 15.5))
  )
  expect_equal(fit$coefficients[["slope"]], -8.592166, tolerance = 1e-4)
  expect_equal(fit$diagnostics$calculated_mn, 10000, tolerance = 1e-3)
  expect_equal(fit$diagnostics$calculated_mw, 500000, tolerance = 1e-3)
})

test_that("a fit that misses the known averages gives a warning", {
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)
  # So far from the answer that the optimizer gets stuck
  local_mocked_bindings(.broad_standard_start = function(...) c(20, 0))

  expect_warning(
    .fit_hamielec(broad_std$time, broad_std$signal, 50000, 150000, NULL),
    ">5% error"
  )
})

# -- Bake tests ----------------------------------------------------------------

test_that("step_sec_broad_standard creates MW column on bake", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      output_col = "calibrated_mw",
      extrapolation = "none"
    )

  suppressWarnings(prepped <- recipes::prep(rec))
  result <- recipes::bake(prepped, new_data = NULL)

  expect_true("calibrated_mw" %in% names(result))
  expect_s3_class(result$calibrated_mw, "measure_list")

  # Check values are reasonable (log MW between 3 and 8) for non-NA values
  mw_values <- result$calibrated_mw[[1]]$value
  valid_values <- mw_values[!is.na(mw_values)]
  expect_true(length(valid_values) > 0)
  expect_true(all(valid_values >= 2 & valid_values <= 8))
})

test_that("step_sec_broad_standard returns MW in Daltons when log_output = FALSE", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      log_output = FALSE,
      extrapolation = "none"
    )

  suppressWarnings(prepped <- recipes::prep(rec))
  result <- recipes::bake(prepped, new_data = NULL)

  # Values should be in Daltons (typically > 100)
  mw_values <- result$mw[[1]]$value
  valid_values <- mw_values[!is.na(mw_values)]
  expect_true(length(valid_values) > 0)
  expect_true(all(valid_values > 100))
})

test_that("step_sec_broad_standard warns for out-of-range data", {
  skip_if_not_installed("measure")

  # Create data that extends beyond calibration range
  time <- seq(5, 25, by = 0.1)
  signal <- dnorm(time, mean = 15, sd = 3)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = time, value = signal))
  )

  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      extrapolation = "warn"
    )

  # Warning is emitted during prep (when it internally bakes training data)
  expect_warning(
    recipes::prep(rec),
    "outside calibration range"
  )
})

test_that("step_sec_broad_standard returns NA for out-of-range with extrapolation='none'", {
  skip_if_not_installed("measure")

  # Create data that extends beyond typical range
  time <- seq(5, 25, by = 0.1)
  signal <- dnorm(time, mean = 15, sd = 3)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = time, value = signal))
  )

  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      extrapolation = "none"
    )

  suppressWarnings(prepped <- recipes::prep(rec))
  result <- recipes::bake(prepped, new_data = NULL)

  mw_values <- result$mw[[1]]$value
  cal_range <- prepped$steps[[1]]$calibration_range

  # Values outside calibration range should be NA
  expect_true(all(is.na(mw_values[time < cal_range[1]])))
  expect_true(all(is.na(mw_values[time > cal_range[2]])))
})

# -- Different fit types -------------------------------------------------------

test_that("step_sec_broad_standard works with linear fit", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      fit_type = "linear",
      extrapolation = "none"
    )

  suppressWarnings(prepped <- recipes::prep(rec))
  result <- recipes::bake(prepped, new_data = NULL)

  expect_true("mw" %in% names(result))

  # Check coefficients
  coefs <- prepped$steps[[1]]$calibration_coefficients
  expect_equal(length(coefs), 2)
  expect_true(all(c("intercept", "slope") %in% names(coefs)))
})

test_that("Hamielec calibration rejects a quadratic fit", {
  # Two averages cannot determine three coefficients
  expect_error(
    recipes::recipe(~., data = create_test_sec_data()) |>
      step_sec_broad_standard(
        broad_standard = create_broad_standard(),
        known_mn = 50000,
        known_mw = 150000,
        fit_type = "quadratic"
      ),
    "cannot determine three coefficients"
  )
})

# -- Column name flexibility ---------------------------------------------------

test_that("step_sec_broad_standard accepts various column names", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()

  # Test with 'volume' and 'response' columns
  broad_std1 <- data.frame(
    volume = seq(10, 20, by = 0.1),
    response = dnorm(seq(10, 20, by = 0.1), mean = 15, sd = 1.5)
  )

  rec1 <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std1,
      known_mn = 50000,
      known_mw = 150000,
      extrapolation = "none"
    )

  expect_no_error(suppressWarnings(recipes::prep(rec1)))

  # Test with 'retention' and 'ri' columns
  broad_std2 <- data.frame(
    retention = seq(10, 20, by = 0.1),
    ri = dnorm(seq(10, 20, by = 0.1), mean = 15, sd = 1.5)
  )

  rec2 <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std2,
      known_mn = 50000,
      known_mw = 150000,
      extrapolation = "none"
    )

  expect_no_error(suppressWarnings(recipes::prep(rec2)))
})

# -- Print and tidy methods ----------------------------------------------------

test_that("step_sec_broad_standard print method works", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      extrapolation = "none"
    )

  expect_output(print(rec), "broad standard")
  expect_output(print(rec), "hamielec")
  expect_output(print(rec), "linear")

  suppressWarnings(prepped <- recipes::prep(rec))
  expect_output(print(prepped), "Mn err")
  expect_output(print(prepped), "Mw err")
})

test_that("step_sec_broad_standard tidy method returns expected structure", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      extrapolation = "none"
    )

  suppressWarnings(prepped <- recipes::prep(rec))
  tidy_result <- recipes::tidy(prepped, number = 1)

  expect_s3_class(tidy_result, "tbl_df")

  # Expected columns
  expect_true("method" %in% names(tidy_result))
  expect_true("fit_type" %in% names(tidy_result))
  expect_true("known_mn" %in% names(tidy_result))
  expect_true("known_mw" %in% names(tidy_result))
  expect_true("known_dispersity" %in% names(tidy_result))
  expect_true("calculated_mn" %in% names(tidy_result))
  expect_true("calculated_mw" %in% names(tidy_result))
  expect_true("calculated_dispersity" %in% names(tidy_result))
  expect_true("mn_error_pct" %in% names(tidy_result))
  expect_true("mw_error_pct" %in% names(tidy_result))
  expect_true("dispersity_error_pct" %in% names(tidy_result))
  expect_true("calibration_min" %in% names(tidy_result))
  expect_true("calibration_max" %in% names(tidy_result))
  expect_true("coefficients" %in% names(tidy_result))

  # Validate values
  expect_equal(tidy_result$method, "hamielec")
  expect_equal(tidy_result$fit_type, "linear")
  expect_equal(tidy_result$known_mn, 50000)
  expect_equal(tidy_result$known_mw, 150000)
  expect_equal(tidy_result$known_dispersity, 3.0)
})

# -- Integration with other steps ----------------------------------------------

test_that("step_sec_broad_standard integrates with step_sec_mw_averages", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      output_col = "log_mw",
      extrapolation = "warn"
    ) |>
    step_sec_mw_averages(measures = "log_mw")

  suppressWarnings(prepped <- recipes::prep(rec))
  suppressWarnings(result <- recipes::bake(prepped, new_data = NULL))

  # Should have MW average columns
  expect_true("mw_mn" %in% names(result))
  expect_true("mw_mw" %in% names(result))
  expect_true("mw_dispersity" %in% names(result))
})

# -- Integral method tests -----------------------------------------------------

test_that("step_sec_broad_standard integral method requires reference_mwd", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(
        broad_standard = broad_std,
        known_mn = 50000,
        known_mw = 150000,
        method = "integral"
      ),
    "requires.*reference_mwd"
  )
})

test_that("step_sec_broad_standard validates reference_mwd columns", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  # Missing cumulative column
  bad_ref <- data.frame(mw = c(1000, 10000, 100000))
  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(
        broad_standard = broad_std,
        known_mn = 50000,
        known_mw = 150000,
        method = "integral",
        reference_mwd = bad_ref
      ),
    "mw.*cumulative"
  )
})

test_that("step_sec_broad_standard validates reference_mwd cumulative range", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  # Cumulative values > 1
  bad_ref <- data.frame(
    mw = c(1000, 10000, 100000),
    cumulative = c(0.1, 0.5, 1.5)
  )
  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_broad_standard(
        broad_standard = broad_std,
        known_mn = 50000,
        known_mw = 150000,
        method = "integral",
        reference_mwd = bad_ref
      ),
    "cumulative.*0 and 1"
  )
})

test_that("step_sec_broad_standard integral method works with valid reference", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  # Create a reference cumulative MWD matching the broad standard
  # Use log-normal distribution parameterized by Mn and Mw
  ref_mw <- 10^seq(3, 6, length.out = 50)
  # Approximation: for log-normal, sigma^2 = log(Mw/Mn)
  sigma_sq <- log(150000 / 50000)
  mu <- log(50000) + sigma_sq / 2 # Mn = exp(mu - sigma^2/2)
  ref_cum <- stats::plnorm(ref_mw, meanlog = mu, sdlog = sqrt(sigma_sq))

  reference_mwd <- data.frame(mw = ref_mw, cumulative = ref_cum)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      method = "integral",
      reference_mwd = reference_mwd,
      extrapolation = "none"
    )

  prepped <- recipes::prep(rec)
  expect_s3_class(prepped, "recipe")

  # Check that tidy returns correct method
  tidy_result <- recipes::tidy(prepped, number = 1)
  expect_equal(tidy_result$method, "integral")
})

# A standard with a known calibration curve. The reference distribution comes from
# the normal distribution function, not from the package's own summation.
create_known_standard <- function(log_mw_at, spacing) {
  volume <- seq(8, 20, by = spacing)
  fine <- seq(8, 20, by = 0.001)
  weight <- dnorm(fine, mean = 14, sd = 1)
  known <- seq(8, 20, length.out = 200)

  list(
    trace = data.frame(volume = volume, signal = dnorm(volume, 14, 1)),
    mn = sum(weight) / sum(weight / 10^log_mw_at(fine)),
    mw = sum(weight * 10^log_mw_at(fine)) / sum(weight),
    reference = data.frame(
      mw = 10^log_mw_at(known),
      cumulative = pnorm(known, mean = 14, sd = 1, lower.tail = FALSE)
    )
  )
}

fit_known_standard <- function(standard, integration_range = c(8, 20), ...) {
  data <- tibble::tibble(sample_id = "test")
  data$ri <- measure::new_measure_list(list(
    measure::new_measure_tbl(
      location = standard$trace$volume,
      value = standard$trace$signal
    )
  ))
  prepped <- recipes::recipe(~., data = data) |>
    step_sec_broad_standard(
      broad_standard = standard$trace,
      known_mn = standard$mn,
      known_mw = standard$mw,
      integration_range = integration_range,
      extrapolation = "none",
      ...
    ) |>
    recipes::prep()
  prepped$steps[[1]]$calibration_coefficients
}

test_that("integral method recovers a known curve at any sample spacing", {
  curves <- list(
    linear = function(volume) 10 - 0.35 * volume,
    quadratic = function(volume) 12.2 - 0.65 * volume + 0.0105 * volume^2
  )
  # Three standard deviations either side of the peak
  volume <- seq(11, 17, by = 0.5)

  for (truth in names(curves)) {
    log_mw_at <- curves[[truth]]
    for (spacing in c(0.02, 0.1)) {
      coefs <- fit_known_standard(
        create_known_standard(log_mw_at, spacing),
        fit_type = "quadratic",
        method = "integral",
        reference_mwd = create_known_standard(log_mw_at, spacing)$reference
      )
      fitted <- coefs["intercept"] +
        coefs["slope"] * volume +
        coefs["quadratic"] * volume^2

      # Within 1% in molecular weight
      expect_lt(max(abs(10^(fitted - log_mw_at(volume)) - 1)), 0.01)
    }
  }
})

test_that("names on the known averages do not reach the coefficients", {
  standard <- create_known_standard(function(volume) 10 - 0.35 * volume, 0.05)
  standard$mn <- c(Mn = standard$mn)
  standard$mw <- c(Mw = standard$mw)

  for (fit_type in c("linear", "quadratic")) {
    coefs <- fit_known_standard(
      standard,
      fit_type = fit_type,
      method = "integral",
      reference_mwd = standard$reference
    )
    expect_named(
      coefs,
      c("intercept", "slope", "quadratic")[seq_along(coefs)]
    )
  }
})

test_that("linear Hamielec and integral fits recover a known line", {
  log_mw_at <- function(volume) 10 - 0.35 * volume
  standard <- create_known_standard(log_mw_at, spacing = 0.05)
  volume <- seq(11, 17, by = 0.5)

  hamielec <- fit_known_standard(standard)
  integral <- fit_known_standard(
    standard,
    method = "integral",
    reference_mwd = standard$reference
  )

  for (coefs in list(hamielec, integral)) {
    fitted <- coefs["intercept"] + coefs["slope"] * volume
    expect_lt(max(abs(10^(fitted - log_mw_at(volume)) - 1)), 0.01)
  }
})

test_that("the fitted line falls for narrow and broad standards", {
  # A symmetric peak gives the same Mn and Mw for a rising line. The slopes give
  # dispersities of 1.05, 1.2, 1.5 and 3.
  volume <- seq(11, 17, by = 0.5)

  for (slope in c(-0.1, -0.2, -0.28, -0.45)) {
    log_mw_at <- function(volume) 5 + slope * (volume - 14)
    standard <- create_known_standard(log_mw_at, spacing = 0.05)
    fits <- list(
      fit_known_standard(standard),
      fit_known_standard(
        standard,
        method = "integral",
        reference_mwd = standard$reference
      ),
      fit_known_standard(
        standard,
        fit_type = "quadratic",
        method = "integral",
        reference_mwd = standard$reference
      )
    )
    for (coefs in fits) {
      fitted <- outer(volume, seq_along(coefs) - 1, `^`) %*% coefs
      expect_lt(max(abs(10^(fitted - log_mw_at(volume)) - 1)), 0.01)
    }
  }
})

test_that("the default range covers the whole standard", {
  log_mw_at <- function(volume) 10 - 0.35 * volume
  volume <- seq(11, 17, by = 0.5)
  worst_error <- function(coefs) {
    fitted <- coefs["intercept"] + coefs["slope"] * volume
    max(abs(10^(fitted - log_mw_at(volume)) - 1))
  }

  # Cutting this standard at 5% of its height gives an error of 17%
  clean <- create_known_standard(log_mw_at, spacing = 0.02)
  noisy <- clean
  set.seed(173)
  noise <- rnorm(nrow(noisy$trace), sd = 0.003 * max(noisy$trace$signal))
  noisy$trace$signal <- noisy$trace$signal + noise

  for (standard in list(clean, noisy)) {
    expect_no_warning(
      hamielec <- fit_known_standard(standard, integration_range = NULL)
    )
    expect_no_warning(
      integral <- fit_known_standard(
        standard,
        integration_range = NULL,
        method = "integral",
        reference_mwd = standard$reference
      )
    )
    expect_lt(worst_error(hamielec), 0.02)
    expect_lt(worst_error(integral), 0.02)
  }
})

test_that("the default range warns when it may hold more than the polymer", {
  standard <- create_known_standard(
    function(volume) 10 - 0.35 * volume,
    spacing = 0.02
  )
  height <- max(standard$trace$signal)
  volume <- standard$trace$volume
  fit_with <- function(added, ...) {
    standard$trace$signal <- standard$trace$signal + added * height
    fit_known_standard(standard, ...)
  }

  expect_range_warning <- function(added, message) {
    expect_warning(
      fit_with(added, integration_range = NULL),
      message,
      class = "measure_sec_broad_standard_range"
    )
  }

  solvent <- 0.4 * exp(-((volume - 19) / 0.15)^2 / 2)
  expect_range_warning(0.004, "reaches the end of its trace")
  expect_range_warning(solvent, "2 separate peaks")
  # Both sides, and a slope that starts at zero
  expect_range_warning(-0.01, "is at -1% of the highest signal")
  expect_range_warning(-0.01 * (volume - 8) / 12, "is at -0.[0-9]+% of")

  # The user's own range is taken as given
  expect_no_warning(fit_with(solvent, integration_range = c(8, 18)))
})

test_that("a broad standard without a peak gives a warning", {
  set.seed(173)
  volume <- seq(8, 20, by = 0.02)
  noise <- data.frame(volume = volume, signal = rnorm(length(volume)))

  expect_warning(
    points <- .broad_standard_points(noise$volume, noise$signal, NULL),
    "No peak rises above the noise"
  )
  expect_equal(points, seq_along(volume))
})

test_that("missing readings in a broad standard are left out", {
  standard <- create_known_standard(function(volume) 10 - 0.35 * volume, 0.05)
  complete <- fit_known_standard(standard, integration_range = NULL)
  standard$trace <- rbind(
    standard$trace,
    data.frame(volume = c(14.01, NA), signal = c(NA, 0.1))
  )

  expect_equal(fit_known_standard(standard, integration_range = NULL), complete)
})

# -- Additional coverage tests -------------------------------------------------

test_that("step_sec_broad_standard errors on insufficient data points", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()

  # Create standard with only 5 points (need at least 10)
  sparse_std <- data.frame(
    time = seq(14, 16, by = 0.5),
    signal = dnorm(seq(14, 16, by = 0.5), mean = 15, sd = 0.5)
  )

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = sparse_std,
      known_mn = 50000,
      known_mw = 150000
    )

  expect_error(
    recipes::prep(rec),
    "Insufficient data points"
  )
})

test_that("step_sec_broad_standard respects integration_range", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      integration_range = c(13, 17),
      extrapolation = "none"
    )

  suppressWarnings(prepped <- recipes::prep(rec))

  # Calibration range should match integration_range
  cal_range <- prepped$steps[[1]]$calibration_range
  expect_equal(cal_range[1], 13, tolerance = 0.1)
  expect_equal(cal_range[2], 17, tolerance = 0.1)
})

test_that("step_sec_broad_standard reports convergence diagnostics", {
  skip_if_not_installed("measure")

  test_data <- create_test_sec_data()
  broad_std <- create_broad_standard(mn = 50000, mw = 150000)

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_broad_standard(
      broad_standard = broad_std,
      known_mn = 50000,
      known_mw = 150000,
      extrapolation = "none"
    )

  suppressWarnings(prepped <- recipes::prep(rec))

  # Convergence should be 0 for successful optimization
  diag <- prepped$steps[[1]]$calibration_diagnostics
  expect_equal(diag$convergence, 0)
  expect_true(!is.null(diag$iterations))
  expect_true(!is.null(diag$final_objective))
})
