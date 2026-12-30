# Values drawn by the molecular-weight plots, checked against known samples.

volume <- seq(8, 18, by = 0.02)
true_log_mw <- 10 - 0.35 * volume
standards <- data.frame(retention = c(9, 11, 13, 15, 17))
standards$log_mw <- 10 - 0.35 * standards$retention

curve_column <- function(value) {
  measure::new_measure_list(
    list(measure::new_measure_tbl(location = volume, value = value))
  )
}

calibrated <- function(id, signal, log_output = TRUE) {
  data <- tibble::tibble(sample_id = id)
  data$ri <- curve_column(signal)
  data$rg <- curve_column(10^(-1.7 + 0.588 * true_log_mw))
  recipes::recipe(~., data = data) |>
    recipes::update_role(sample_id, new_role = "id") |>
    step_sec_conventional_cal(
      measures = "ri",
      standards = standards,
      fit_type = "linear",
      log_output = log_output
    ) |>
    recipes::prep() |>
    suppressWarnings() |>
    recipes::bake(new_data = NULL) |>
    suppressWarnings()
}

two_peaks <- 0.5 * dnorm(volume, 11, 0.5) + 0.5 * dnorm(volume, 15, 0.5)
drawn <- function(plot, layer = 1) ggplot2::ggplot_build(plot)$data[[layer]]

# In log10 M, a Gaussian peak at volume v is a Gaussian at 10 - 0.35 v whose SD
# is 0.35 times as wide.
true_density <- function(log_mw) {
  0.5 *
    dnorm(log_mw, 10 - 0.35 * 11, 0.175) +
    0.5 * dnorm(log_mw, 10 - 0.35 * 15, 0.175)
}

test_that("plot_sec_mwd() draws the known distribution from either MW scale", {
  for (log_output in c(TRUE, FALSE)) {
    data <- calibrated("two", two_peaks, log_output)
    curve <- drawn(plot_sec_mwd(data, show_averages = FALSE))
    expect_equal(curve$y, true_density(curve$x), tolerance = 0.005)
    expect_equal(range(curve$x), range(true_log_mw), tolerance = 1e-6)

    cumulative <- drawn(
      plot_sec_mwd(data, type = "cumulative", show_averages = FALSE)
    )
    at_valley <- approx(cumulative$x, cumulative$y, 10 - 0.35 * 13)$y
    expect_equal(at_valley, 0.5, tolerance = 1e-3)
    expect_equal(max(cumulative$y), 1)
  }
})

test_that("plot_sec_mwd() matches step_sec_mw_distribution()", {
  data <- calibrated("two", two_peaks)
  data$.integration_window <- list(tibble::tibble(start = 9.5, end = 13))
  step <- recipes::recipe(~., data = data) |>
    step_sec_mw_distribution(measures = "ri", mw_col = "mw", n_points = NULL) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)
  curve <- drawn(plot_sec_mwd(data, show_averages = FALSE))
  expect_equal(curve$x, step$ri[[1]]$location)
  expect_equal(curve$y, step$ri[[1]]$value)
})

test_that("bound samples keep their own curve and the log10 scale", {
  data <- dplyr::bind_rows(
    calibrated("narrow", dnorm(volume, 13, 0.3)),
    calibrated("two", two_peaks)
  )
  for (plot in list(
    plot_sec(data, sample_id = "sample_id", show_averages = FALSE),
    ggplot2::autoplot(sec_results(data), show_averages = FALSE)
  )) {
    curves <- split(drawn(plot), ~group)
    expect_length(curves, 2)
    narrow <- curves[[1]]
    expect_equal(narrow$x[which.max(narrow$y)], 5.45, tolerance = 1e-3)
    expect_equal(curves[[2]]$y, true_density(curves[[2]]$x), tolerance = 0.005)
  }
})

test_that("scattering molecular weights that are not monotonic still conserve mass", {
  data <- calibrated("two", two_peaks, log_output = FALSE)
  wobble <- 10^(true_log_mw + 0.02 * rep_len(c(-1, 1), length(volume)))
  data$mw <- curve_column(wobble)
  curve <- drawn(plot_sec_mwd(data, show_averages = FALSE))
  expect_equal(sum(curve$y) * diff(curve$x[1:2]), 1, tolerance = 1e-6)
  expect_equal(
    sum(curve$y * curve$x) / sum(curve$y),
    10 - 0.35 * 13,
    tolerance = 0.005
  )
})

test_that("a binned distribution keeps the mass in its first and last bins", {
  # Molecular weight rises and falls again, with signal right up to both ends
  data <- tibble::tibble(sample_id = "flat")
  data$ri <- curve_column(rep(1, length(volume)))
  data$mw <- curve_column(5 - abs(volume - 13) / 5)
  curve <- drawn(plot_sec_mwd(data, show_averages = FALSE))
  area <- sum(diff(curve$x) * (curve$y[-1] + curve$y[-nrow(curve)]) / 2)
  expect_equal(area, 1, tolerance = 1e-6)
})

test_that("a window between readings matches the calculated distribution", {
  # Readings 1 mL apart, so the window edges must be interpolated
  coarse <- seq(8, 18, by = 1)
  column <- function(value) {
    measure::new_measure_list(
      list(measure::new_measure_tbl(location = coarse, value = value))
    )
  }
  for (scale in c("absolute", "log10")) {
    log_mw <- 10 - 0.35 * coarse
    # A negative reading just outside the window must also match
    reading <- dnorm(coarse, 13, 2)
    reading[coarse == 10] <- -0.01
    signal <- column(reading)
    mw <- column(if (scale == "log10") log_mw else 10^log_mw)
    window <- list(integration_range = c(10.5, 15.5), excluded_regions = NULL)
    expect_no_warning(
      plotted <- .sec_plot_distribution(signal[[1]], mw[[1]], scale, window)
    )
    expected <- suppressWarnings(.generate_mw_distribution(
      coarse,
      signal[[1]]$value,
      type = "both",
      calibration = NULL,
      n_points = NULL,
      mw_range = NULL,
      normalize = TRUE,
      mw_measure = mw[[1]],
      mw_scale = scale,
      integration_range = window$integration_range
    ))
    expect_equal(plotted, expected)
  }
  # On the absolute scale the edge is halfway between the two molar masses
  absolute <- .sec_plot_distribution(
    signal[[1]],
    list(location = coarse, value = 10^log_mw),
    "absolute",
    window
  )
  expect_equal(
    max(absolute$cumulative$location),
    log10(mean(10^(10 - 0.35 * c(10, 11))))
  )
})

test_that("unusable readings in an excluded region do not change the plot", {
  coarse <- seq(8, 18, by = 1)
  signal <- list(location = coarse, value = dnorm(coarse, 13, 2))
  mw <- list(location = coarse, value = 10 - 0.35 * coarse)
  mw$value[coarse == 11] <- NA
  window <- list(
    integration_range = NULL,
    excluded_regions = tibble::tibble(
      start = 10.5,
      end = 11.5,
      purpose = "both"
    )
  )
  expected <- .generate_mw_distribution(
    coarse,
    signal$value,
    type = "both",
    calibration = NULL,
    n_points = NULL,
    mw_range = NULL,
    normalize = TRUE,
    mw_measure = mw,
    mw_scale = "log10",
    excluded_regions = window$excluded_regions
  )
  expect_equal(.sec_plot_distribution(signal, mw, "log10", window), expected)
})

test_that("unusable readings under the peak are left out of the plot", {
  data <- calibrated("two", two_peaks)
  data$mw[[1]]$value[c(1:20, 150)] <- NA
  curve <- drawn(plot_sec_mwd(data, show_averages = FALSE))
  expect_true(all(is.finite(curve$y)))
  expect_equal(curve$y, true_density(curve$x), tolerance = 0.005)
})

test_that("a distribution without a signal is an error", {
  data <- calibrated("two", two_peaks)
  expect_error(
    plot_sec_mwd(data["mw"], show_averages = FALSE),
    "needs a detector signal"
  )
  expect_error(plot_sec_mwd(data, concentration_col = "uv"), "not found")
})

test_that("conformation and composition plots read log10 molecular weights", {
  for (log_output in c(TRUE, FALSE)) {
    data <- calibrated("two", two_peaks, log_output)
    label <- drawn(plot_sec_conformation(data, type = "rg_mw"), 3)$label
    expect_equal(label, "slope = 0.59")

    data$composition_a <- curve_column(rep(0.4, length(volume)))
    composition <- drawn(plot_sec_composition(data))
    expect_equal(sort(composition$x), sort(true_log_mw), tolerance = 1e-6)
  }
})

test_that("measure_sec_compare() overlays distributions and names samples", {
  narrow <- calibrated("narrow", dnorm(volume, 13, 0.3))
  two <- calibrated("two", two_peaks)
  comparison <- measure_sec_compare(narrow, two)
  expect_equal(comparison$samples, c("narrow", "two"))
  curves <- split(drawn(comparison$plot), ~group)
  expect_equal(curves[[2]]$y, true_density(curves[[2]]$x), tolerance = 0.005)
  expect_gt(max(curves[[1]]$y), 2 * max(curves[[2]]$y))

  expect_equal(
    measure_sec_compare(Batch = narrow, calibrated("x", two_peaks))$samples,
    c("Batch", "Sample 2")
  )
})
