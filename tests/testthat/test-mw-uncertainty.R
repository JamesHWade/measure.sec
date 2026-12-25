uncertain_averages <- function(signal, standards, fit_type = "linear", ...) {
  data <- sec_truth_data(list(signal))
  suppressWarnings(
    recipes::recipe(~., data = data) |>
      recipes::update_role(sample_id, new_role = "id") |>
      step_sec_conventional_cal(
        measures = "ri",
        standards = standards,
        fit_type = fit_type,
        extrapolation = "linear",
        output_col = "log_mw"
      ) |>
      step_sec_mw_averages(
        measures = "ri",
        integration_range = c(10.5, 15.5),
        include_uncertainty = TRUE,
        ...
      ) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  )
}

test_that("reported uncertainty matches the spread from refitted standards", {
  skip_on_cran()
  set.seed(301)
  metrics <- c("mw_mn", "mw_mw", "mw_mz", "mw_dispersity")
  for (dispersity in c(1.1, 2)) {
    signal <- sec_truth_signal(1e5, dispersity)
    spread <- replicate(150, {
      baked <- uncertain_averages(signal, sec_truth_standards(0.02))
      unlist(baked[metrics])
    })
    reported <- uncertain_averages(
      signal,
      sec_truth_standards(0.02),
      calibration_error = 0.02
    )
    ratio <- unlist(reported[paste0(metrics, "_uncertainty")]) /
      apply(spread, 1, stats::sd)
    expect_true(all(ratio > 0.8 & ratio < 1.25))
  }
})

test_that("95% intervals cover the true averages", {
  skip_on_cran()
  set.seed(302)
  # The integration range is part of the measurand here, so that the test
  # checks the stated sources of uncertainty and not truncation.
  exact <- uncertain_averages(
    sec_truth_signal(1e5, 2),
    sec_truth_standards(),
    calibration_error = 0.02
  )
  metrics <- c("mw_mn", "mw_mw", "mw_dispersity")
  covered <- replicate(200, {
    baked <- uncertain_averages(
      sec_truth_signal(1e5, 2, noise = 0.001),
      sec_truth_standards(0.02)
    )
    half <- stats::qt(0.975, 8) *
      unlist(baked[paste0(metrics, "_uncertainty")])
    abs(unlist(baked[metrics]) - unlist(exact[metrics])) < half
  })
  coverage <- rowMeans(covered)
  expect_true(all(coverage > 0.89))
  expect_true(all(coverage < 0.995))
})

test_that("detector noise adds to the uncertainty", {
  set.seed(303)
  quiet <- uncertain_averages(
    sec_truth_signal(1e5, 1.1),
    sec_truth_standards(),
    calibration_error = 1e-6
  )
  noisy <- uncertain_averages(
    sec_truth_signal(1e5, 1.1, noise = 0.01),
    sec_truth_standards(),
    calibration_error = 1e-6
  )
  expect_gt(noisy$mw_mw_uncertainty, 10 * quiet$mw_mw_uncertainty)
})

test_that("the stored design reproduces every calibration type", {
  skip_if_not_installed("mgcv")
  set.seed(304)
  standards <- sec_truth_standards(0.01)
  location <- c(9, 12, 13.33, 17)
  for (type in c("linear", "quadratic", "cubic", "fifth", "gam")) {
    data <- sec_truth_data(list(rep(1, 4)), time = location)
    trained <- suppressWarnings(
      recipes::recipe(~., data = data) |>
        step_sec_conventional_cal(
          measures = "ri",
          standards = standards,
          fit_type = type,
          extrapolation = "linear",
          output_col = "log_mw"
        ) |>
        recipes::prep()
    )
    curve <- recipes::bake(trained, new_data = NULL)$log_mw
    model <- .sec_mw_curve_calibration(curve)
    design <- .sec_calibration_design(model, location)
    beta <- stats::coef(trained$steps[[1]]$calibration_fit)
    expect_equal(
      as.numeric(design %*% beta),
      as.numeric(curve[[1]]$value),
      tolerance = 1e-6,
      label = type
    )
  }
})

test_that("a given standard error works when the fit has no residual error", {
  signal <- sec_truth_signal(1e5, 2)
  # Two standards leave no degrees of freedom for a line.
  exact <- sec_truth_standards()
  for (standards in list(exact, exact[c(1, 10), ])) {
    location <- seq(11, 15, by = 1)
    fit <- stats::lm(log_mw ~ location, standards)
    fit$residuals[] <- 0
    model <- .sec_calibration_model(fit, range(standards$location), "linear")
    expect_false(is.null(model$unscaled))
    slices <- list(
      location = location,
      mw = 10^sec_truth_log_mw(location),
      weight = c(1, 2, 3, 2, 1),
      segment = rep(1L, 5)
    )
    result <- .sec_mw_uncertainty(
      slices,
      readings = location,
      noise = 0,
      model = model,
      calibration_error = 0.02
    )
    expect_true(all(is.finite(result) & result > 0))
  }
})

test_that("noise at interpolated limits matches repeated measurement", {
  skip_on_cran()
  set.seed(305)
  time <- seq(8, 18, by = 0.5)
  clean <- 1 + sec_truth_signal(1e5, 2, time = time)
  curve <- measure::new_measure_tbl(time, sec_truth_log_mw(time))
  slices <- function(value) {
    .sec_mw_slices(
      measure::new_measure_tbl(time, value),
      mw_curve = curve,
      mw_scale = "log10",
      integration_range = c(10.9, 14.9)
    )
  }
  averages <- replicate(4000, {
    x <- slices(clean + rnorm(length(time), sd = 0.005))
    c(
      mn = sum(x$weight) / sum(x$weight / x$mw),
      mw = sum(x$weight * x$mw) / sum(x$weight),
      mz = sum(x$weight * x$mw^2) / sum(x$weight * x$mw)
    )
  })
  reported <- .sec_mw_uncertainty(
    slices(clean),
    readings = time,
    noise = 0.005,
    calibration_error = 1e-12
  )
  expect_equal(
    unname(reported[1:3]),
    unname(apply(averages, 1, stats::sd)),
    tolerance = 0.05
  )
})
