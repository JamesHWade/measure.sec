#!/usr/bin/env Rscript

# Qualify the packaged SEC unknowns without changing the fixture.
#
# Usage:
#   Rscript tools/fixture-qualification/unknowns.R <measure.sec> <output-dir>
#
# The script calibrates on the raw standards, runs the public recipe on each
# unknown and repeats the integration without package code. Both must return the
# molecular weights the unknown was made from.

options(warn = 1) # Print the calibration diagnostics alongside each recipe.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop(
    "Usage: Rscript tools/fixture-qualification/unknowns.R ",
    "<measure.sec-repository> <output-directory>",
    call. = FALSE
  )
}

repo <- normalizePath(args[[1]], mustWork = TRUE)
output <- normalizePath(args[[2]], mustWork = FALSE)
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
}

suppressPackageStartupMessages({
  library(measure.sec)
  library(measure)
  library(recipes)
})

installed_fixture <- function(name) {
  src <- new.env()
  installed <- new.env()
  load(file.path(repo, "data", paste0(name, ".rda")), envir = src)
  utils::data(list = name, package = "measure.sec", envir = installed)
  stopifnot(identical(src[[name]], installed[[name]]), !is.null(src[[name]]))
  installed[[name]]
}
unknowns <- installed_fixture("sec_raw_unknowns")
standards_raw <- installed_fixture("sec_raw_standards")

# The tutorial takes each standard's retention time as the center of the upper
# half of its peak, after the default straight-line baseline. This small
# independent implementation keeps the calibration input auditable instead of
# reading a fitted recipe step.
independent_baseline <- function(data) {
  index <- seq_len(nrow(data))
  edge_size <- max(1L, floor(0.05 * length(index)))
  left <- head(index, edge_size)
  right <- tail(index, edge_size)
  signal <- data$ri_mv
  baseline <- mean(signal[left]) +
    (index - mean(left)) *
      (mean(signal[right]) - mean(signal[left])) /
      (mean(right) - mean(left))
  list(location = data$time_min, signal = signal - baseline)
}

standard_apex <- function(data) {
  corrected <- independent_baseline(data)
  top <- corrected$signal > max(corrected$signal) / 2
  data.frame(
    standard_name = data$standard_name[[1]],
    mp = data$mp[[1]],
    log_mw = data$log_mp[[1]],
    retention = stats::weighted.mean(
      corrected$location[top],
      corrected$signal[top]
    ),
    stringsAsFactors = FALSE
  )
}

standard_groups <- split(standards_raw, standards_raw$standard_name)
standard_apices <- do.call(rbind, lapply(standard_groups, standard_apex))
standard_apices <- standard_apices[order(standard_apices$retention), ]
row.names(standard_apices) <- NULL

calibration <- stats::lm(
  log_mw ~ stats::poly(retention, 3),
  data = standard_apices
)
calibration_range <- range(standard_apices$retention)
slice_weights <- function(x, signal) {
  dx <- diff(x)
  stopifnot(length(dx) >= 1L, all(dx > 0), all(is.finite(signal)))
  pmax(signal, 0) * (c(0, dx) + c(dx, 0)) / 2
}

moments <- function(weight, mass) {
  stopifnot(all(is.finite(mass) & mass > 0), sum(weight) > 0)
  total <- sum(weight)
  c(
    mn = total / sum(weight / mass),
    mw = sum(weight * mass) / total,
    mz = sum(weight * mass^2) / sum(weight * mass)
  )
}

recipe_for_unknown <- function(data) {
  recipes::recipe(ri_mv + time_min ~ sample_id, data = data) |>
    recipes::update_role(sample_id, new_role = "id") |>
    measure::step_measure_input_long(
      ri_mv,
      location = dplyr::vars(time_min),
      col_name = "ri"
    ) |>
    # The drift is curved, so a straight line between the ends does not fit it.
    step_sec_baseline(measures = "ri", method = "rf") |>
    step_sec_integration_window(measures = "ri") |>
    # Unknown-HMW elutes before the first standard, so it is extrapolated.
    step_sec_conventional_cal(
      measures = "ri",
      standards = standard_apices[c("retention", "log_mw")],
      fit_type = "cubic"
    ) |>
    step_sec_mw_averages(measures = "ri")
}

qualify_unknown <- function(data) {
  prepped <- recipes::prep(recipe_for_unknown(data))
  baked <- recipes::bake(prepped, new_data = NULL)
  x <- baked$ri[[1]]$location
  y <- baked$ri[[1]]$value
  window <- baked$.integration_window[[1]]
  # The window is set between readings. Use its ends as slices of their own.
  ends <- c(window$start, window$end)
  inside <- x > ends[1] & x < ends[2]
  slice_x <- c(ends[1], x[inside], ends[2])
  slice_y <- stats::approx(x, y, slice_x)$y
  weights <- slice_weights(slice_x, slice_y)
  mass <- 10^stats::predict(calibration, data.frame(retention = slice_x))
  direct <- moments(weights, mass)
  calibrated <- slice_x >= calibration_range[1] &
    slice_x <= calibration_range[2]
  recipe_values <- unlist(baked[c("mw_mn", "mw_mw", "mw_mz")])
  if (
    !isTRUE(all.equal(
      unname(recipe_values),
      unname(direct),
      tolerance = 1e-8
    ))
  ) {
    stop(
      "Independent integration disagrees with the installed recipe for ",
      data$sample_id[[1L]]
    )
  }
  data.frame(
    sample_id = data$sample_id[[1]],
    assigned_mn = data$true_mn[[1]],
    assigned_mw = data$true_mw[[1]],
    assigned_mz = data$true_mz[[1]],
    assigned_dispersity = data$true_dispersity[[1]],
    recipe_mn = recipe_values[["mw_mn"]],
    recipe_mw = recipe_values[["mw_mw"]],
    recipe_mz = recipe_values[["mw_mz"]],
    direct_mn = direct[["mn"]],
    direct_mw = direct[["mw"]],
    direct_mz = direct[["mz"]],
    window_start = ends[1],
    window_end = ends[2],
    calibrated_area_fraction = sum(weights[calibrated]) / sum(weights),
    stringsAsFactors = FALSE
  )
}

unknown_groups <- split(unknowns, unknowns$sample_id)
results <- do.call(rbind, lapply(unknown_groups, qualify_unknown))
row.names(results) <- NULL

# Broadening of 0.1 min moves Mn and Mw by 0.55%. The rest of the 3% is for the
# curved baseline and the noise, which hide the ends of a broad distribution.
error <- function(moment) {
  results[[paste0("recipe_", moment)]] /
    results[[paste0("assigned_", moment)]] -
    1
}
within_range <- results$calibrated_area_fraction > 0.99
stopifnot(
  identical(results$sample_id[!within_range], "Unknown-HMW"),
  all(abs(error("mn")[within_range]) < 0.03),
  all(abs(error("mw")[within_range]) < 0.03)
)
write.csv(
  results,
  file.path(output, "unknown-moment-qualification.csv"),
  row.names = FALSE
)

# A second control checks the arithmetic with a deliberately known distribution
# on the same direct calculator. Three parts of the signal have MW 5,000 and
# one part has MW 20,000, so the expected moments are analytic.
control_signal <- c(0, 3, 0, 0, 1, 0)
control_mass <- c(5000, 5000, 5000, 20000, 20000, 20000)
control <- moments(
  slice_weights(seq_along(control_signal), control_signal),
  control_mass
)
expected <- c(
  mn = 80000 / 13,
  mw = 8750,
  mz = 118750000 / 8750
)
if (
  !isTRUE(all.equal(control[c("mn", "mw", "mz")], expected, tolerance = 1e-10))
) {
  stop("Known-weight moment control failed.", call. = FALSE)
}
control_output <- data.frame(
  moment = names(expected),
  expected = unname(expected),
  direct_observed = unname(control[names(expected)]),
  stringsAsFactors = FALSE
)
control_data <- data.frame(id = "known-weight-control")
control_data$signal <- measure::new_measure_list(list(
  measure::new_measure_tbl(seq_along(control_signal), control_signal)
))
control_data$mass <- measure::new_measure_list(list(
  measure::new_measure_tbl(seq_along(control_mass), control_mass)
))
control_recipe <- recipes::recipe(~., data = control_data) |>
  step_sec_mw_averages(
    measures = "signal",
    mw_col = "mass",
    mw_scale = "absolute",
    output_cols = c("mn", "mw", "mz")
  )
control_baked <- recipes::bake(
  recipes::prep(control_recipe),
  new_data = NULL
)
public_observed <- unname(as.numeric(control_baked[
  1,
  c(
    "mw_mn",
    "mw_mw",
    "mw_mz"
  )
]))
if (!isTRUE(all.equal(public_observed, unname(expected), tolerance = 1e-10))) {
  stop("Public known-weight moment control failed.", call. = FALSE)
}
control_output$public_recipe_observed <- public_observed
write.csv(
  control_output,
  file.path(output, "known-weight-control.csv"),
  row.names = FALSE
)

# Keep the output useful without requiring a plotting package. The upper panel
# shows the reported Mw against the assigned metadata; the lower panel shows
# how much of each peak lies between the first and last standard.
png(
  file.path(output, "unknown-moment-qualification.png"),
  width = 1200,
  height = 900,
  res = 140
)
par(mfrow = c(2, 1), mar = c(3.5, 4.5, 1, 1))
finite <- is.finite(results$assigned_mw)
parity_limits <- range(
  c(
    results$assigned_mw[finite],
    results$recipe_mw[finite]
  ),
  finite = TRUE
)
plot(
  results$assigned_mw[finite],
  results$recipe_mw[finite],
  log = "xy",
  xlim = parity_limits,
  ylim = parity_limits,
  pch = 19,
  col = "#0072B2",
  xlab = "Assigned Mw (Da)",
  ylab = "Recipe Mw (Da)"
)
abline(0, 1, lty = 2, col = "grey50")
par(mar = c(5.7, 4.5, 1, 1))
barplot(
  results$calibrated_area_fraction,
  names.arg = results$sample_id,
  las = 2,
  ylim = c(0, 1),
  ylab = "Fraction of the peak in range",
  col = "#A44200"
)
dev.off()

metadata <- data.frame(
  installed_package = find.package("measure.sec"),
  calibration_mapping = "cubic fit to independently baseline-corrected raw-standard peaks",
  calibrated_interval = paste(calibration_range, collapse = " to "),
  area_definition = paste(
    "sum(pmax(baseline-corrected signal, 0) * trapezoid widths)",
    "between the first and last standard divided by the same quantity",
    "over the integration window"
  ),
  stringsAsFactors = FALSE
)
write.csv(
  metadata,
  file.path(output, "qualification-metadata.csv"),
  row.names = FALSE
)

cat("Qualified", nrow(results), "unknowns.\n")
cat("Calibration interval (min):", calibration_range, "\n")
print(
  results[, c(
    "sample_id",
    "recipe_mn",
    "assigned_mn",
    "recipe_mw",
    "assigned_mw",
    "calibrated_area_fraction"
  )],
  row.names = FALSE
)
cat("Known-weight moment control passed.\n")
