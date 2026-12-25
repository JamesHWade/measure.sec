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
