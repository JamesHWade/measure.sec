window_averages <- function(signals, ...) {
  data <- sec_truth_data(signals)
  suppressWarnings(
    sec_truth_recipe(data) |>
      step_sec_integration_window(...) |>
      step_sec_mw_averages(measures = "ri") |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  )
}

median_error <- function(baked, truth) {
  found <- vapply(
    baked[c("mw_mn", "mw_mw", "mw_mz")],
    stats::median,
    numeric(1)
  )
  abs(unname(found) / unname(truth) - 1)
}

test_that("noise does not distort averages across dispersities", {
  set.seed(101)
  for (dispersity in c(1.1, 2, 4)) {
    truth <- sec_truth_averages(1e5, dispersity)
    for (noise in c(0, 0.005, 0.01)) {
      signals <- replicate(
        20,
        sec_truth_signal(1e5, dispersity, noise = noise),
        simplify = FALSE
      )
      error <- median_error(window_averages(signals), truth)
      label <- paste("dispersity", dispersity, "noise", noise)
      expect_lt(error[1], 0.02, label = paste("Mn error,", label))
      expect_lt(error[2], 0.02, label = paste("Mw error,", label))
      # The far tail of a broad distribution sits below the detection limit.
      expect_lt(
        error[3],
        if (dispersity == 4) 0.12 else 0.05,
        label = paste("Mz error,", label)
      )
    }
  }
})

test_that("both populations of a bimodal sample are kept", {
  set.seed(102)
  mw <- c(4e5, 8e3)
  dispersity <- c(1.1, 1.1)
  fraction <- c(0.3, 0.7)
  signals <- replicate(
    20,
    sec_truth_signal(mw, dispersity, fraction, noise = 0.01),
    simplify = FALSE
  )
  error <- median_error(
    window_averages(signals),
    sec_truth_averages(mw, dispersity, fraction)
  )
  expect_true(all(error < 0.05))
})

test_that("each sample gets its own window unless a shared one is requested", {
  set.seed(103)
  training <- sec_truth_data(list(sec_truth_signal(3e5, 1.1, noise = 0.005)))
  later <- sec_truth_data(list(sec_truth_signal(5e3, 1.1, noise = 0.005)))

  own <- recipes::recipe(~., data = training) |>
    step_sec_integration_window(measures = "ri") |>
    recipes::prep()
  window <- recipes::bake(own, new_data = later)$.integration_window[[1]]
  peak <- (12 - log10(5e3)) / 0.55
  expect_lt(window$start, peak)
  expect_gt(window$end, peak)

  shared <- recipes::recipe(~., data = training) |>
    step_sec_integration_window(measures = "ri", scope = "training") |>
    recipes::prep()
  window <- recipes::bake(shared, new_data = later)$.integration_window[[1]]
  expect_lt(window$end, peak)
})

test_that("the window ignores the elution unit and scan direction", {
  signal <- sec_truth_signal(1e5, 2)
  minutes <- .sec_signal_span(sec_truth_time, signal)
  seconds <- .sec_signal_span(sec_truth_time * 60, signal)
  reversed <- .sec_signal_span(rev(sec_truth_time), rev(signal))
  expect_equal(seconds$start, minutes$start * 60)
  expect_equal(seconds$end, minutes$end * 60)
  expect_equal(reversed, minutes)
})

test_that("a molecular-weight curve is not treated as signal", {
  data <- sec_truth_data(list(sec_truth_signal(1e5, 1.1)))
  trained <- sec_truth_recipe(data) |>
    step_sec_integration_window() |>
    recipes::prep()
  expect_equal(recipes::tidy(trained, number = 2)$terms, "ri")
})

test_that("unusable traces are reported", {
  set.seed(104)
  empty <- sec_truth_data(list(stats::rnorm(length(sec_truth_time))))
  expect_warning(
    recipes::recipe(~., data = empty) |>
      step_sec_integration_window(measures = "ri") |>
      recipes::prep(),
    "No signal above noise"
  )
  offset <- sec_truth_data(list(sec_truth_signal(1e5, 2) + 0.2))
  expect_warning(
    recipes::recipe(~., data = offset) |>
      step_sec_integration_window(measures = "ri") |>
      recipes::prep(),
    "end of the trace"
  )
})

test_that("a sparsely sampled population counts by its area", {
  location <- c(seq(3, 7, by = 0.001), seq(7.1, 18, by = 0.1))
  value <- exp(-0.5 * ((location - 5) / 0.2)^2) +
    0.1 * exp(-0.5 * ((location - 15) / 0.2)^2)
  span <- .sec_signal_span(location, value)
  expect_gt(span$end, 15)
})

test_that("an excluded solvent peak does not hide the polymer", {
  time <- seq(2, 18, by = 0.01)
  signal <- exp(-0.5 * ((time - 5) / 0.3)^2) +
    60 * exp(-0.5 * ((time - 15) / 0.3)^2)
  data <- sec_truth_data(list(signal), time = time)
  data$.excluded_regions <- list(tibble::tibble(
    start = 13,
    end = 17,
    purpose = "integration",
    reason = "solvent"
  ))
  for (scope in c("sample", "training")) {
    window <- recipes::recipe(~., data = data) |>
      step_sec_integration_window(measures = "ri", scope = scope) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
    window <- window$.integration_window[[1]]
    expect_lt(window$start, 4.5)
    expect_lt(window$end, 8)
  }
})

test_that("a fixed limit applies before the polymer is detected", {
  time <- seq(2, 18, by = 0.01)
  signal <- exp(-0.5 * ((time - 5) / 0.3)^2) +
    60 * exp(-0.5 * ((time - 15) / 0.3)^2)
  data <- sec_truth_data(list(signal), time = time)
  for (scope in c("sample", "training")) {
    window <- recipes::recipe(~., data = data) |>
      step_sec_integration_window(measures = "ri", end = 10, scope = scope) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
    window <- window$.integration_window[[1]]
    expect_equal(window$end, 10)
    expect_true(window$start > 3 && window$start < 4.7)
  }

  signal <- rev(signal)
  data <- sec_truth_data(list(signal), time = time)
  window <- recipes::recipe(~., data = data) |>
    step_sec_integration_window(measures = "ri", start = 10) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)
  window <- window$.integration_window[[1]]
  expect_equal(window$start, 10)
  expect_true(window$end > 15.3 && window$end < 17)
})
