# Chromatograms with known molecular-weight averages. Each population has a
# log-normal weight distribution, and log10(M) is linear in elution time.

sec_truth_time <- seq(8, 18, by = 0.01)
sec_truth_log_mw <- function(time) 12 - 0.55 * time

sec_truth_standards <- function(error = 0) {
  mw <- c(1e6, 5e5, 2e5, 1e5, 5e4, 2e4, 1e4, 5e3, 2e3, 1e3)
  data.frame(
    location = (12 - log10(mw)) / 0.55,
    log_mw = log10(mw) + stats::rnorm(length(mw), sd = error)
  )
}

sec_truth_signal <- function(
  mw,
  dispersity,
  fraction = 1,
  noise = 0,
  time = sec_truth_time
) {
  log_m <- sec_truth_log_mw(time) * log(10)
  signal <- 0
  for (i in seq_along(mw)) {
    width <- sqrt(log(dispersity[i]))
    center <- log(mw[i]) - width^2 / 2
    signal <- signal + fraction[i] * stats::dnorm(log_m, center, width)
  }
  signal / max(signal) + stats::rnorm(length(time), sd = noise)
}

sec_truth_averages <- function(mw, dispersity, fraction = 1) {
  fraction <- fraction / sum(fraction)
  mw_average <- sum(fraction * mw)
  c(
    mn = 1 / sum(fraction * dispersity / mw),
    mw = mw_average,
    mz = sum(fraction * mw^2 * dispersity) / mw_average
  )
}

sec_truth_data <- function(signals, time = sec_truth_time) {
  data <- tibble::tibble(sample_id = paste0("s", seq_along(signals)))
  data$ri <- measure::new_measure_list(lapply(signals, function(value) {
    measure::new_measure_tbl(location = time, value = value)
  }))
  data
}

sec_truth_recipe <- function(data) {
  recipes::recipe(~., data = data) |>
    recipes::update_role(sample_id, new_role = "id") |>
    step_sec_conventional_cal(
      measures = "ri",
      standards = sec_truth_standards(),
      fit_type = "linear",
      extrapolation = "linear",
      output_col = "log_mw"
    )
}
