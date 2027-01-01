# The bundled chromatograms are made from the values listed beside them, so the
# traces have to give those values back (#180, #184).

test_that("sec_triple_detect gives its listed molecular weights", {
  skip_if_not_installed("recipes")
  data <- measure.sec::sec_triple_detect
  standards <- data.frame(
    retention = measure.sec::sec_ps_standards$retention_time,
    log_mw = measure.sec::sec_ps_standards$log_mp
  )

  # One calibration standard is 14% off its curve, and PMMA-High starts just
  # before the first standard. Both give a warning.
  result <- suppressWarnings(
    recipes::recipe(
      ri_signal + elution_time + known_mw + known_dispersity ~ sample_id,
      data = data
    ) |>
      recipes::update_role(sample_id, new_role = "id") |>
      measure::step_measure_input_long(
        ri_signal,
        location = dplyr::vars(elution_time),
        col_name = "ri"
      ) |>
      step_sec_baseline(measures = "ri") |>
      step_sec_integration_window(measures = "ri") |>
      step_sec_conventional_cal(measures = "ri", standards = standards) |>
      step_sec_mw_averages(measures = "ri") |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  )

  # Broadening of 0.1 min on a slope of 0.45 decades/min moves Mn and Mw by
  # 0.55%. The rest of the 1% is for noise and baseline drift.
  expect_equal(nrow(result), 12L)
  known_mn <- result$known_mw / result$known_dispersity
  expect_lt(max(abs(result$mw_mw / result$known_mw - 1)), 0.01)
  expect_lt(max(abs(result$mw_mn / known_mn - 1)), 0.01)
})

test_that("sec_triple_detect has the delays and scattering it documents", {
  data <- measure.sec::sec_triple_detect
  # Minutes on each side of the apex that hold the whole peak.
  half_width <- c("PS-50K" = 1, "PS-100K" = 1, "PS-500K" = 1, "PMMA-High" = 4)
  for (id in names(half_width)) {
    trace <- data[data$sample_id == id, ]
    time <- trace$elution_time
    apex <- time[which.max(trace$ri_signal)]
    peak <- abs(time - apex) < half_width[[id]]
    # The first and last 1.5 minutes hold no sample.
    above_baseline <- function(signal) {
      ends <- time < 6.5 | time > 23.5
      (signal - mean(signal[ends]))[peak]
    }
    ri <- above_baseline(trace$ri_signal)
    uv <- above_baseline(trace$uv_signal)
    mals <- above_baseline(trace$mals_signal)
    center <- function(signal) sum(signal * time[peak]) / sum(signal)

    # UV follows concentration, so its whole peak moves by the delay.
    expect_lt(abs(center(uv) - center(ri) + 0.05), 0.01)

    # Scattering over concentration is the weight-average molecular weight.
    mw <- sum(mals) / sum(ri) / trace$dn_dc[1] * 1e5
    expect_lt(abs(mw / trace$known_mw[1] - 1), 0.03)
  }

  # In a narrow standard the MALS delay shows directly. Its weighting by
  # molecular weight moves the peak 0.01 min earlier.
  narrow <- data[data$sample_id == "PS-500K", ]
  lag <- stats::ccf(
    narrow$mals_signal,
    narrow$ri_signal,
    lag.max = 50,
    plot = FALSE
  )
  expect_lt(abs(lag$lag[which.max(lag$acf)] * 0.01 - 0.14), 0.015)
})

# Center of the part of a peak above half its height.
peak_center <- function(time, signal) {
  top <- signal > max(signal) / 2
  stats::weighted.mean(time[top], signal[top])
}

# Straight line through the first and last 5% of the readings.
subtract_line <- function(signal) {
  index <- seq_along(signal)
  n <- floor(0.05 * length(index))
  left <- utils::head(index, n)
  right <- utils::tail(index, n)
  line <- stats::approx(
    c(mean(left), mean(right)),
    c(mean(signal[left]), mean(signal[right])),
    index,
    rule = 2
  )$y
  signal - line
}

raw_standard_times <- function() {
  data <- measure.sec::sec_raw_standards
  traces <- split(data, data$standard_name)
  times <- data.frame(
    retention = vapply(
      traces,
      function(x) peak_center(x$time_min, subtract_line(x$ri_mv)),
      numeric(1)
    ),
    log_mw = vapply(traces, function(x) x$log_mp[1], numeric(1))
  )
  times[order(times$retention), ]
}

test_that("sec_raw_standards elute where their molecular weights put them", {
  times <- raw_standard_times()
  expect_true(all(diff(times$log_mw) < 0))

  reference <- measure.sec::sec_ps_standards
  fit <- stats::lm(log_mp ~ poly(retention_time, 3), data = reference)
  expected <- stats::predict(fit, data.frame(retention_time = times$retention))
  expect_lt(max(abs(10^(times$log_mw - expected) - 1)), 0.01)
})

test_that("sec_raw_unknowns give their listed molecular weights", {
  skip_if_not_installed("recipes")
  skip_if_not_installed("IDPmisc")
  # Two samples keep this short: the curved baseline takes seconds to fit.
  ids <- c("Unknown-B", "Unknown-Bimodal")
  data <- measure.sec::sec_raw_unknowns
  data <- data[data$sample_id %in% ids, ]

  result <- suppressWarnings(
    recipes::recipe(
      ri_mv + time_min + true_mn + true_mw ~ sample_id,
      data = data
    ) |>
      recipes::update_role(sample_id, new_role = "id") |>
      measure::step_measure_input_long(
        ri_mv,
        location = dplyr::vars(time_min),
        col_name = "ri"
      ) |>
      step_sec_baseline(measures = "ri", method = "rf") |>
      step_sec_integration_window(measures = "ri") |>
      step_sec_conventional_cal(
        measures = "ri",
        standards = raw_standard_times()
      ) |>
      step_sec_mw_averages(measures = "ri") |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  )

  expect_equal(nrow(result), 2L)
  expect_lt(max(abs(result$mw_mn / result$true_mn - 1)), 0.02)
  expect_lt(max(abs(result$mw_mw / result$true_mw - 1)), 0.02)
})

test_that("sec_raw_multidetector has the delays it declares", {
  data <- measure.sec::sec_raw_multidetector
  trace <- data[data$sample_id == "PS-DelayStd", ]
  center <- function(signal) peak_center(trace$time_min, subtract_line(signal))
  ri <- center(trace$ri_mv)

  expect_lt(abs(center(trace$uv_au) - ri - trace$delay_uv_ml[1]), 0.01)

  # Scattering weights each species by its molecular weight, which moves the
  # mean of ln(M) up by ln(Mw / Mn). The calibration falls by 1.04 in ln(M) per
  # minute, so the peak comes ln(1.02) / 1.04 = 0.019 min earlier.
  expected <- trace$delay_mals_ml[1] - log(trace$dispersity[1]) / 1.04
  expect_lt(abs(center(trace$mals_mv) - ri - expected), 0.01)
})

# Area of a peak above a straight baseline.
area <- function(signal) sum(subtract_line(signal))

# Mn and Mw from a calibration on sec_ps_standards.
polystyrene_averages <- function(data) {
  standards <- data.frame(
    retention = measure.sec::sec_ps_standards$retention_time,
    log_mw = measure.sec::sec_ps_standards$log_mp
  )
  # One calibration standard is 14% off its curve and gives a warning.
  result <- suppressWarnings(
    recipes::recipe(ri_signal + elution_time ~ sample_id, data = data) |>
      recipes::update_role(sample_id, new_role = "id") |>
      measure::step_measure_input_long(
        ri_signal,
        location = dplyr::vars(elution_time),
        col_name = "ri"
      ) |>
      step_sec_baseline(measures = "ri") |>
      step_sec_integration_window(measures = "ri") |>
      step_sec_conventional_cal(measures = "ri", standards = standards) |>
      step_sec_mw_averages(measures = "ri") |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  )
  listed <- data[match(result$sample_id, data$sample_id), ]
  list(mn = result$mw_mn, mw = result$mw_mw, listed = listed)
}

test_that("sec_copolymer gives its listed molecular weights and compositions", {
  skip_if_not_installed("recipes")
  data <- measure.sec::sec_copolymer
  result <- polystyrene_averages(data)
  listed <- result$listed
  expect_length(result$mw, 6L)
  expect_lt(max(abs(result$mn / (listed$mw / listed$dispersity) - 1)), 0.02)
  expect_lt(max(abs(result$mw / listed$mw - 1)), 0.02)

  # Responses per unit mass of styrene and acrylate, from the script that makes
  # the data.
  for (trace in split(data, data$sample_id)) {
    styrene <- trace$styrene_fraction[1]
    uv <- 1.5 * styrene + 0.02 * (1 - styrene)
    ri <- 0.185 * styrene + 0.068 * (1 - styrene)
    ratio <- area(trace$uv_254_signal) / area(trace$ri_signal)
    expect_lt(abs(ratio / (uv / ri) - 1), 0.01)
  }
})

test_that("sec_branched gives its listed molecular weights and viscosities", {
  skip_if_not_installed("recipes")
  data <- measure.sec::sec_branched
  for (trace in split(data, data$sample_id)) {
    # dn/dc is 0.104. Scattering goes as its square.
    mass <- area(trace$ri_signal) / 0.104
    mw <- area(trace$mals_signal) / 0.104^2 * 1e5 / mass
    viscosity <- area(trace$visc_signal) * 100 / mass
    expect_lt(abs(mw / trace$mw[1] - 1), 0.02)
    expect_lt(abs(viscosity / trace$intrinsic_visc[1] - 1), 0.02)
  }

  # Chains with the same MW times intrinsic viscosity elute together. So a
  # calibration on linear standards reads branched samples low by a known factor.
  result <- polystyrene_averages(data)
  listed <- result$listed
  linear <- listed[listed$topology == "linear", ]
  exponent <- stats::coef(
    stats::lm(log(intrinsic_visc) ~ log(mw), data = linear)
  )[[2]]
  expected <- listed$mw * listed$branching_index^(1 / (1 + exponent))
  expect_length(result$mw, 8L)
  expect_lt(max(abs(result$mw / expected - 1)), 0.02)
})
