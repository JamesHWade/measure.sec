# `sec_triple_detect` is made from the Mw and dispersity listed in the data, so
# the traces have to give those values back (#180).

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
