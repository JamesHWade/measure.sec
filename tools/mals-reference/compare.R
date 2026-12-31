# Compare measure.sec with measured protein runs of known molecular weight.
# See README.md for the declared calculation and tolerance.
#
# Rscript tools/mals-reference/compare.R [output.csv]

suppressPackageStartupMessages({
  library(recipes)
  library(measure)
  library(measure.sec)
})

args <- commandArgs()
script <- sub("^--file=", "", args[startsWith(args, "--file=")])
folder <- dirname(normalizePath(script))
output <- commandArgs(trailingOnly = TRUE)

tolerance <- 0.05
flow_rate <- 0.5
wavelength <- 659
# Cancels between the calibration run and the test runs
solvent_ri <- 1.334
angles <- c(ls49 = 49, ls90 = 90, ls131 = 131)
detectors <- c("ri", names(angles))

runs <- read.csv(file.path(folder, "runs.csv"))

read_run <- function(run) {
  trace <- read.csv(gzfile(file.path(folder, "data", paste0(run, ".csv.gz"))))
  volume <- trace$time_min * flow_rate
  as_curve <- function(value) {
    new_measure_list(list(new_measure_tbl(location = volume, value = value)))
  }
  data <- tibble::tibble(run = run)
  data$ri <- as_curve(trace$ri_riu)
  data$ls49 <- as_curve(trace$ls49_v)
  data$ls90 <- as_curve(trace$ls90_v)
  data$ls131 <- as_curve(trace$ls131_v)
  data
}

start <- function(run) {
  recipe(~., data = read_run(run)) |>
    update_role(run, new_role = "id") |>
    step_sec_baseline(
      measures = detectors,
      left_frac = 0.1,
      right_frac = 0.1,
      method = "median"
    )
}

# Calibrate on the BSA monomer. The injected mass cancels between the detectors,
# so any value will do.
standard <- runs[runs$role == "calibration", ]
calibration <- measure_sec_detector_calibration(
  start(standard$run) |> prep() |> bake(new_data = NULL),
  ri_col = "ri",
  scattering_cols = stats::setNames(names(angles), names(angles)),
  injection_mass = 1,
  mw = standard$expected_mw,
  dn_dc = standard$dn_dc,
  angles = angles,
  laser_wavelength = wavelength,
  solvent_ri = solvent_ri,
  window = c(26.5, 30.5) * flow_rate
)
print(calibration)

measure_run <- function(run) {
  seen <- new.env()
  shift <- run$ls_to_ri_ml
  window <- c(run$window_start_min, run$window_end_min) * flow_rate + shift
  result <- withCallingHandlers(
    start(run$run) |>
      step_sec_detector_delay(
        reference = "ri",
        targets = names(calibration$delay_volumes),
        delay_volumes = calibration$delay_volumes,
        elution_units = "mL",
        method = "interpolate"
      ) |>
      step_sec_detector_broadening(broadening = calibration$broadening) |>
      step_sec_ri(
        measures = "ri",
        dn_dc = run$dn_dc,
        instrument_constant = calibration$constants[["ri"]]
      ) |>
      step_sec_mals(
        mals_col = names(angles),
        concentration_col = "ri",
        dn_dc = run$dn_dc,
        wavelength = wavelength,
        solvent_ri = solvent_ri,
        angles = unname(angles),
        calibration_constant = calibration$constants[names(angles)],
        output_summary = "mals"
      ) |>
      step_sec_mw_averages(
        measures = "ri",
        mw_col = "mw_mals",
        mw_scale = "absolute",
        integration_range = window
      ) |>
      prep() |>
      bake(new_data = NULL),
    warning = function(w) {
      text <- cli::ansi_strip(conditionMessage(w))
      seen$warnings <- c(seen$warnings, strsplit(text, "\n")[[1]][1])
      invokeRestart("muffleWarning")
    }
  )
  data.frame(
    run = run$run,
    role = run$role,
    expected_mw = run$expected_mw,
    mw = result$mw_mw,
    residual_pct = 100 * (result$mw_mw / run$expected_mw - 1),
    dispersity = result$mw_dispersity,
    flags = paste(unique(seen$warnings), collapse = "; ")
  )
}

results <- do.call(rbind, lapply(split(runs, seq_len(nrow(runs))), measure_run))
results$within_tolerance <- abs(results$residual_pct) <= 100 * tolerance
rownames(results) <- NULL
print(results, digits = 4, right = FALSE)
if (length(output) > 0) {
  write.csv(results, output[1], row.names = FALSE)
}

tests <- results[results$role == "test", ]
if (!all(tests$within_tolerance)) {
  stop(
    "Outside the declared tolerance: ",
    paste(tests$run[!tests$within_tolerance], collapse = ", ")
  )
}
