# ==============================================================================
# Tests for step_sec_universal_cal
# ==============================================================================

test_that("step_sec_universal_cal requires Mark-Houwink parameters", {
  skip_if_not_installed("measure")

  log_mw <- seq(3, 6, by = 0.05)
  conc <- dnorm(log_mw, mean = 4.5, sd = 0.5)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = log_mw, value = conc))
  )

  # Missing K_sample and a_sample

  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_universal_cal(
        calibration = data.frame(x = 1:10, log_eta_m = 10:1)
      ),
    "K_sample.*a_sample"
  )
})

test_that("step_sec_universal_cal validates K_sample", {
  skip_if_not_installed("measure")

  log_mw <- seq(3, 6, by = 0.05)
  conc <- dnorm(log_mw, mean = 4.5, sd = 0.5)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = log_mw, value = conc))
  )

  # Negative K_sample
  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_universal_cal(
        calibration = data.frame(x = 1:10, log_eta_m = 10:1),
        K_sample = -0.0001,
        a_sample = 0.7
      ),
    "K_sample.*positive"
  )

  # Zero K_sample
  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_universal_cal(
        calibration = data.frame(x = 1:10, log_eta_m = 10:1),
        K_sample = 0,
        a_sample = 0.7
      ),
    "K_sample.*positive"
  )
})

test_that("step_sec_universal_cal validates a_sample range", {
  skip_if_not_installed("measure")

  log_mw <- seq(3, 6, by = 0.05)
  conc <- dnorm(log_mw, mean = 4.5, sd = 0.5)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = log_mw, value = conc))
  )

  # a_sample > 1
  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_universal_cal(
        calibration = data.frame(x = 1:10, log_eta_m = 10:1),
        K_sample = 0.0001,
        a_sample = 1.5
      ),
    "a_sample.*between 0 and 1"
  )

  # a_sample <= 0
  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_universal_cal(
        calibration = data.frame(x = 1:10, log_eta_m = 10:1),
        K_sample = 0.0001,
        a_sample = 0
      ),
    "a_sample.*between 0 and 1"
  )
})

test_that("step_sec_universal_cal requires calibration", {
  skip_if_not_installed("measure")

  log_mw <- seq(3, 6, by = 0.05)
  conc <- dnorm(log_mw, mean = 4.5, sd = 0.5)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = log_mw, value = conc))
  )

  # No calibration provided
  expect_error(
    recipes::recipe(~., data = test_data) |>
      step_sec_universal_cal(
        K_sample = 0.0001,
        a_sample = 0.7
      ),
    "calibration"
  )
})

test_that("step_sec_universal_cal print method works", {
  skip_if_not_installed("measure")

  log_mw <- seq(3, 6, by = 0.05)
  conc <- dnorm(log_mw, mean = 4.5, sd = 0.5)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = log_mw, value = conc))
  )

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_universal_cal(
      calibration = data.frame(x = 1:10, log_eta_m = 10:1),
      K_sample = 0.000128,
      a_sample = 0.690
    )

  expect_output(print(rec), "universal")
})

test_that("step_sec_universal_cal tidy method returns expected structure", {
  skip_if_not_installed("measure")

  log_mw <- seq(3, 6, by = 0.05)
  conc <- dnorm(log_mw, mean = 4.5, sd = 0.5)

  test_data <- tibble::tibble(sample_id = "test")
  test_data$ri <- measure::new_measure_list(
    list(measure::new_measure_tbl(location = log_mw, value = conc))
  )

  rec <- recipes::recipe(~., data = test_data) |>
    step_sec_universal_cal(
      calibration = data.frame(x = 1:10, log_eta_m = 10:1),
      K_sample = 0.000128,
      a_sample = 0.690
    )

  tidy_result <- recipes::tidy(rec, number = 1)

  expect_s3_class(tidy_result, "tbl_df")
  expect_true("K_sample" %in% names(tidy_result))
  expect_true("a_sample" %in% names(tidy_result))
  expect_true("K_standard" %in% names(tidy_result))
  expect_true("a_standard" %in% names(tidy_result))
})

# -- Known molecular weights ---------------------------------------------------

universal_retention <- seq(10, 20, by = 0.5)
universal_log_mw <- function(retention) 9 - 0.3 * retention

universal_data <- function(samples = 1, viscosity = NULL) {
  curves <- function(value) {
    measure::new_measure_list(rep(
      list(measure::new_measure_tbl(
        location = universal_retention,
        value = value
      )),
      samples
    ))
  }
  data <- tibble::tibble(sample_id = letters[seq_len(samples)])
  data$ri <- curves(dnorm(universal_retention, 15, 1))
  if (!is.null(viscosity)) {
    data$iv <- curves(viscosity)
  }
  data
}

universal_standards <- function(offset = 0) {
  retention <- seq(10, 20, by = 1)
  data.frame(
    retention = retention,
    log_mw = universal_log_mw(retention) + offset
  )
}

universal_mw <- function(data, ...) {
  result <- recipes::recipe(~., data = data) |>
    step_sec_universal_cal(measures = "ri", ...) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)
  lapply(result$mw_universal, function(curve) curve$value)
}

test_that("Mark-Houwink parameters convert standard to sample MW", {
  standard_mw <- 10^universal_log_mw(universal_retention)
  # [eta]M is shared, so K_s * M_s^(1 + a_s) = K * M^(1 + a)
  expected <- (1.14e-4 * standard_mw^1.716 / 1.28e-4)^(1 / 1.69)
  convert <- function(calibration) {
    universal_mw(
      universal_data(),
      calibration = calibration,
      K_sample = 1.28e-4,
      a_sample = 0.69
    )[[1]]
  }

  standards <- universal_standards()
  expect_equal(convert(standards), expected)
  expect_equal(
    convert(data.frame(
      retention = standards$retention,
      mw = 10^standards$log_mw
    )),
    expected
  )
  expect_equal(convert(lm(log_mw ~ retention, data = standards)), expected)
  expect_equal(
    convert(data.frame(
      retention = standards$retention,
      log_eta_m = log10(1.14e-4) + 1.716 * standards$log_mw
    )),
    expected
  )
})

test_that("a measured intrinsic viscosity replaces sample parameters", {
  # A branched sample: its viscosity follows no single Mark-Houwink line
  sample_mw <- 10^(9.2 - 0.3 * universal_retention)
  eta_m <- 1.14e-4 * (10^universal_log_mw(universal_retention))^1.716
  viscosity <- eta_m / sample_mw
  viscosity[c(1, 2, 3)] <- c(NA, 0, -1)
  data <- universal_data(viscosity = viscosity)
  expected <- replace(sample_mw, 1:3, NA)

  expect_equal(
    universal_mw(
      data,
      calibration = universal_standards(),
      intrinsic_visc_col = "iv"
    )[[1]],
    expected
  )
  # Sample parameters do not override the measurement
  expect_equal(
    universal_mw(
      data,
      calibration = universal_standards(),
      intrinsic_visc_col = "iv",
      K_sample = 1,
      a_sample = 0.5
    )[[1]],
    expected
  )
})

test_that("viscosity problems stop the step", {
  data <- universal_data(viscosity = rep(0.5, length(universal_retention)))
  calibrate <- function(data, ...) {
    universal_mw(data, calibration = universal_standards(), ...)
  }

  expect_error(calibrate(data, intrinsic_visc_col = "missing"), "not found")

  attr(data$iv, "sec_intrinsic_viscosity_unit") <- "mL/g"
  expect_error(calibrate(data, intrinsic_visc_col = "iv"), "is in mL/g")
  expect_no_error(
    calibrate(
      data,
      intrinsic_visc_col = "iv",
      K_standard = 0.0114,
      viscosity_units = "mL/g"
    )
  )
})

test_that("calibration_col applies each sample's own calibration", {
  data <- universal_data(samples = 2)
  data$calibration <- list(universal_standards(), universal_standards(0.2))
  # Identical polymers, so the result is the standard's molecular weight
  result <- universal_mw(
    data,
    calibration_col = "calibration",
    K_sample = 1.14e-4,
    a_sample = 0.716
  )

  standard_mw <- 10^universal_log_mw(universal_retention)
  expect_equal(result[[1]], standard_mw)
  expect_equal(result[[2]], standard_mw * 10^0.2)
})

test_that("unusable calibrations fail when the recipe is prepped", {
  data <- universal_data()
  data$text <- "a"
  calibrate <- function(...) {
    universal_mw(data, K_sample = 1e-4, a_sample = 0.7, ...)
  }
  standards <- universal_standards()

  expect_error(calibrate(calibration = standards["log_mw"]), "retention")
  expect_error(calibrate(calibration = standards["retention"]), "log_eta_m")
  expect_error(calibrate(calibration = standards[1:3, ]), "at least four")
  expect_error(calibrate(calibration_col = "missing"), "not found")
  expect_error(calibrate(calibration_col = "text"), "list column")
  expect_error(
    calibrate(calibration = standards, calibration_col = "text"),
    "not both"
  )
})
