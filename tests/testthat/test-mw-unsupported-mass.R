averages <- function(data, range = NULL) {
  sec_truth_recipe(data) |>
    step_sec_mw_averages(measures = "ri", integration_range = range) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)
}

test_that("extrapolated mass is reported even for linear extrapolation", {
  # Half of this sample is heavier than the largest standard.
  data <- sec_truth_data(list(sec_truth_signal(1.5e6, 1.5)))
  expect_warning(
    averages(data, range = c(8, 18)),
    class = "measure_sec_extrapolated_mass"
  )
})

test_that("a bracketed sample inside a window gives no warning", {
  set.seed(201)
  data <- sec_truth_data(list(sec_truth_signal(5e4, 1.2, noise = 0.002)))
  expect_no_warning(
    averages(data, range = c(12, 15)),
    class = "measure_sec_extrapolated_mass"
  )
  expect_no_warning(
    averages(data, range = c(12, 15)),
    class = "measure_sec_baseline_mass"
  )
})

test_that("baseline noise in an unlimited integration is reported", {
  set.seed(202)
  data <- sec_truth_data(list(sec_truth_signal(5e4, 1.2, noise = 0.005)))
  expect_warning(
    suppressWarnings(
      averages(data),
      classes = "measure_sec_extrapolated_mass"
    ),
    class = "measure_sec_baseline_mass"
  )
})

test_that("a trace without any peak is reported as baseline", {
  set.seed(4)
  data <- sec_truth_data(list(rnorm(length(sec_truth_time), sd = 0.01)))
  prepped <- sec_truth_recipe(data) |>
    step_sec_mw_averages(measures = "ri")
  expect_warning(
    suppressWarnings(
      recipes::prep(prepped) |> recipes::bake(new_data = NULL),
      classes = "measure_sec_extrapolated_mass"
    ),
    class = "measure_sec_baseline_mass"
  )
})
