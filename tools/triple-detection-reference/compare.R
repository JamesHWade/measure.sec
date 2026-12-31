# Compare measure.sec with measured triple detection runs of dextran standards.
# See README.md for the declared calculation and limits.
#
# Rscript tools/triple-detection-reference/compare.R [output.csv]

suppressPackageStartupMessages({
  library(recipes)
  library(measure)
  library(measure.sec)
})

args <- commandArgs()
script <- sub("^--file=", "", args[startsWith(args, "--file=")])
folder <- dirname(normalizePath(script))
output <- commandArgs(trailingOnly = TRUE)

wavelength <- 640
solvent_ri <- 1.333
nominal_dextran_mw <- 68000

runs <- read.csv(file.path(folder, "runs.csv"))
runs$injected_mg <- runs$concentration_mg_ml * runs$volume_ul / 1000

read_run <- function(run) {
  file <- paste0(run$session, "_", run$run, ".csv.gz")
  trace <- read.csv(gzfile(file.path(folder, "data", file)))
  as_curve <- function(value) {
    new_measure_list(list(
      new_measure_tbl(location = trace$volume_ml, value = value)
    ))
  }
  data <- tibble::tibble(run = paste(run$session, run$run))
  data$ri <- as_curve(trace$ri_mv)
  data$rals <- as_curve(trace$rals_mv)
  data$dp <- as_curve(trace$dp_pa / 1000)
  data$ip <- as_curve(trace$ip_kpa)
  data
}

start <- function(run) {
  kept <- 20.1 - 12
  recipe(~., data = read_run(run)) |>
    update_role(run, new_role = "id") |>
    step_sec_baseline(
      measures = c("ri", "rals", "dp"),
      left_frac = 2 / kept,
      right_frac = 0.2 / kept,
      method = "median"
    ) |>
    step_sec_viscometer(dp_col = "dp", ip_col = "ip")
}

calibrate <- function(run) {
  measure_sec_detector_calibration(
    start(run) |> prep() |> bake(new_data = NULL),
    ri_col = "ri",
    scattering_cols = c(rals = "rals"),
    visc_col = "specific_visc",
    injection_mass = run$injected_mg,
    mw = run$assigned_mw,
    dispersity = run$assigned_dispersity,
    intrinsic_visc = run$assigned_iv_dl_g,
    dn_dc = run$dn_dc,
    log_mw_slope = 0.5,
    angles = c(rals = 90),
    laser_wavelength = wavelength,
    solvent_ri = solvent_ri,
    window = c(run$window_start_ml, run$window_end_ml)
  )
}

# Warnings are part of the result, so collect them.
with_warnings <- function(code) {
  seen <- new.env()
  value <- withCallingHandlers(
    code,
    warning = function(w) {
      seen$warnings <- c(seen$warnings, gsub("\\s+", " ", conditionMessage(w)))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, flags = paste(unique(seen$warnings), collapse = "; "))
}

measure_run <- function(run, calibration, constants = calibration$constants) {
  start(run) |>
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
      instrument_constant = constants[["ri"]]
    ) |>
    step_sec_integration_window(
      measures = "ri",
      start = run$window_start_ml,
      end = run$window_end_ml,
      auto_detect = FALSE
    ) |>
    step_sec_triple_detection(
      scattering_cols = c(rals = "rals"),
      dn_dc = run$dn_dc,
      calibration_constants = constants,
      angles = c(rals = 90),
      laser_wavelength = wavelength,
      solvent_ri = solvent_ri
    ) |>
    step_sec_mw_averages(measures = "ri", mw_col = "mw_triple") |>
    prep() |>
    bake(new_data = NULL)
}

summarize_run <- function(run, measured, flags) {
  concentration <- measured$ri[[1]]
  inside <- concentration$location >= run$window_start_ml &
    concentration$location <= run$window_end_ml
  step <- diff(concentration$location[1:2])
  data.frame(
    session = run$session,
    run = run$run,
    mw = measured$mw_mw,
    mn = measured$mw_mn,
    dispersity = measured$mw_dispersity,
    iv_dl_g = measured$.triple_detection[[1]]$iv_area,
    recovered_pct = 100 *
      sum(concentration$value[inside]) *
      step *
      1000 /
      run$injected_mg,
    flags = flags
  )
}

run_of <- function(session, role) {
  runs[runs$session == session & runs$role == role, ]
}

sessions <- unique(runs$session)
calibrations <- lapply(
  stats::setNames(sessions, sessions),
  function(session) with_warnings(calibrate(run_of(session, "calibration")))
)
for (session in sessions) {
  cat("\n", session, "\n", sep = "")
  print(calibrations[[session]]$value)
  if (nzchar(calibrations[[session]]$flags)) {
    cat("Warnings:", calibrations[[session]]$flags, "\n")
  }
}

dextran <- do.call(
  rbind,
  lapply(sessions, function(session) {
    run <- run_of(session, "test")
    result <- with_warnings(measure_run(run, calibrations[[session]]$value))
    summarize_run(run, result$value, result$flags)
  })
)
omnisec <- read.csv(file.path(folder, "omnisec.csv"))
omnisec <- omnisec[match(dextran$session, omnisec$session), ]

# The 2017 pullulan with the constants of another session, but its own delays
pullulan <- run_of("2017-09-12", "calibration")
across <- with_warnings(measure_run(
  pullulan,
  calibrations[["2017-09-12"]]$value,
  calibrations[["2018-02-21"]]$value$constants
))
across <- summarize_run(pullulan, across$value, across$flags)

comparison <- function(check, runs, quantity, value, reference, limit_pct) {
  data.frame(
    check = check,
    session = runs$session,
    run = runs$run,
    quantity = quantity,
    value = value,
    reference = reference,
    difference_pct = 100 * (value / reference - 1),
    limit_pct = limit_pct,
    flags = runs$flags
  )
}
results <- rbind(
  comparison("A", dextran, "Mw", dextran$mw, omnisec$mw, 5),
  comparison("A", dextran, "IV", dextran$iv_dl_g, omnisec$iv_dl_g, 5),
  comparison("B", dextran, "Mw", dextran$mw, nominal_dextran_mw, 10),
  comparison("C", across, "Mw", across$mw, pullulan$assigned_mw, 10),
  comparison("none", dextran, "Mn", dextran$mn, omnisec$mn, NA),
  comparison(
    "none",
    dextran,
    "dispersity",
    dextran$dispersity,
    omnisec$dispersity,
    NA
  ),
  comparison(
    "none",
    dextran,
    "recovered mass (%)",
    dextran$recovered_pct,
    omnisec$recovered_pct,
    NA
  )
)
results$within_limit <- abs(results$difference_pct) <= results$limit_pct
cat("\n")
print(results[names(results) != "flags"], digits = 4, right = FALSE)
cat("\nWarnings:", unique(results$flags), sep = "\n")
if (length(output) > 0) {
  write.csv(results, output[1], row.names = FALSE)
}

# A missing result is a miss too
missed <- which(!is.na(results$limit_pct) & !(results$within_limit %in% TRUE))
if (length(missed) > 0) {
  stop(
    "Missing or outside the declared limit: ",
    paste(
      results$check[missed],
      results$session[missed],
      results$quantity[missed],
      collapse = ", "
    )
  )
}
