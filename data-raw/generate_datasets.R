# ==============================================================================
# Generate SEC Triple-Detector Dataset
#
# Creates synthetic multi-detector SEC data for testing and examples. Each
# sample is built from its listed Mw and dispersity, so a calculation on the
# traces should return those values. Run from the package root.
# ==============================================================================

library(tibble)
library(dplyr)
library(purrr)

set.seed(42)

# -----------------------------------------------------------------------------
# Parameters
# -----------------------------------------------------------------------------

# Elution time range (minutes)
time_range <- c(5, 25)
time_points <- seq(time_range[1], time_range[2], by = 0.01)
n_points <- length(time_points)

# Flow rate (mL/min)
flow_rate <- 1.0

# Inter-detector delays (mL) - positive means detector sees sample later than RI
# UV is before RI (negative), MALS is after RI (positive)
delay_volumes <- c(ri = 0, uv = -0.05, mals = 0.15)

# A positive target-minus-reference delay moves the target later, as
# `step_sec_detector_delay()` expects.
delay_convention <- "target_later_v1"

# Convert delay volumes to time offsets
delay_times <- delay_volumes / flow_rate # in minutes

# Noise levels (as fraction of peak height)
noise_levels <- c(ri = 0.002, uv = 0.003, mals = 0.005)

# Baseline drift amplitude
baseline_drift <- 0.001

# -----------------------------------------------------------------------------
# Sample Definitions
# -----------------------------------------------------------------------------

# Polymer properties
# dn/dc values in mL/g at 633 nm
# extinction_coef in mL/(mg*cm) at 280 nm (for UV-active polymers)

samples <- tribble(
  ~sample_id        ,
  ~sample_type      ,
  ~polymer_type     ,
  ~known_mw         ,
  ~known_dispersity ,
  ~dn_dc            ,
  ~extinction_coef  ,
  # Polystyrene standards (narrow dispersity, UV-active)
  "PS-1K"           ,
  "standard"        ,
  "polystyrene"     ,
    1000            ,
       1.05         ,
       0.185        ,
       1.2          ,
  "PS-10K"          ,
  "standard"        ,
  "polystyrene"     ,
   10000            ,
       1.03         ,
       0.185        ,
       1.2          ,
  "PS-50K"          ,
  "standard"        ,
  "polystyrene"     ,
   50000            ,
       1.02         ,
       0.185        ,
       1.2          ,
  "PS-100K"         ,
  "standard"        ,
  "polystyrene"     ,
  100000            ,
       1.01         ,
       0.185        ,
       1.2          ,
  "PS-500K"         ,
  "standard"        ,
  "polystyrene"     ,
  500000            ,
       1.01         ,
       0.185        ,
       1.2          ,
  # PMMA samples (broader dispersity, weak UV)
  "PMMA-Low"        ,
  "sample"          ,
  "pmma"            ,
   25000            ,
       1.8          ,
       0.084        ,
       0.1          ,
  "PMMA-Med"        ,
  "sample"          ,
  "pmma"            ,
   75000            ,
       2.0          ,
       0.084        ,
       0.1          ,
  "PMMA-High"       ,
  "sample"          ,
  "pmma"            ,
  200000            ,
       2.2          ,
       0.084        ,
       0.1          ,
  # PEG samples (no UV absorption)
  "PEG-5K"          ,
  "sample"          ,
  "peg"             ,
    5000            ,
       1.1          ,
       0.135        ,
       0.0          ,
  "PEG-20K"         ,
  "sample"          ,
  "peg"             ,
   20000            ,
       1.15         ,
       0.135        ,
       0.0          ,
  # Copolymers (variable UV)
  "Copoly-A"        ,
  "sample"          ,
  "copolymer"       ,
   40000            ,
       1.5          ,
       0.150        ,
       0.6          ,
  "Copoly-B"        ,
  "sample"          ,
  "copolymer"       ,
   80000            ,
       1.7          ,
       0.160        ,
       0.8
)

# -----------------------------------------------------------------------------
# Helper Functions
# -----------------------------------------------------------------------------

# log10(MW) at each elution time, from the cubic fit to `sec_ps_standards` that
# `step_sec_conventional_cal()` makes by default. Every sample uses this curve.
# The bundled PMMA standards fall on it within their scatter.
ps_standards <- local({
  env <- new.env()
  load(file.path("data", "sec_ps_standards.rda"), envir = env)
  env$sec_ps_standards
})
calibration <- lm(log_mp ~ poly(retention_time, 3), data = ps_standards)
time_to_log_mw <- function(time) {
  unname(predict(calibration, data.frame(retention_time = time)))
}

# Standard deviation of the Gaussian broadening from the columns and tubing, in
# minutes. It gives 22,500 plates at 15 minutes.
broadening_sigma <- 0.1

broaden <- function(signal, time, sigma = broadening_sigma) {
  step <- time[2] - time[1]
  weights <- dnorm(outer(time, time, "-"), sd = sigma) * step
  drop(weights %*% signal)
}

# Concentration and concentration times MW at each elution time.
#
# The mass distribution is log-normal in MW. Its two parameters follow from Mw
# and the dispersity: var(ln M) = ln(Mw / Mn), mean(ln M) = ln(Mw) - var / 2.
# Each slice mixes the species that broadening brings together, so light
# scattering sees their summed concentration times MW.
generate_profiles <- function(time, mw, dispersity) {
  log_mw <- time_to_log_mw(time) * log(10)
  variance <- log(dispersity)
  slope <- c(diff(log_mw), log_mw[length(log_mw)] - log_mw[length(log_mw) - 1])
  mass <- dnorm(log_mw, log(mw) - variance / 2, sqrt(variance)) * abs(slope)

  concentration <- broaden(mass, time)
  scattering <- broaden(mass * exp(log_mw), time)

  # The maximum concentration is 1 for every sample.
  list(
    concentration = concentration / max(concentration),
    scattering = scattering / max(concentration)
  )
}

# Add baseline drift
add_drift <- function(signal, time, amplitude) {
  # Slow sinusoidal drift
  drift <- amplitude * sin(2 * pi * time / (max(time) - min(time)))
  signal + drift
}

# Add Gaussian noise
add_noise <- function(signal, noise_level) {
  signal + rnorm(length(signal), 0, noise_level * max(abs(signal)))
}

# Move a target by its delay. A positive delay makes the peak later.
apply_delay <- function(signal, time, delay_time) {
  if (abs(delay_time) < 1e-6) {
    return(signal)
  }

  approx(time + delay_time, signal, xout = time, rule = 2)$y
}

# -----------------------------------------------------------------------------
# Generate Chromatograms
# -----------------------------------------------------------------------------

generate_chromatogram <- function(sample_row, time_points) {
  # Extract sample properties
  sample_id <- sample_row$sample_id
  mw <- sample_row$known_mw
  dispersity <- sample_row$known_dispersity
  dn_dc <- sample_row$dn_dc
  ext_coef <- sample_row$extinction_coef

  profiles <- generate_profiles(time_points, mw, dispersity)
  conc_profile <- profiles$concentration

  # RI signal: proportional to concentration * dn/dc
  ri_base <- conc_profile * dn_dc

  # UV signal: proportional to concentration * extinction coefficient
  uv_base <- conc_profile * ext_coef

  # MALS signal: proportional to concentration * MW * (dn/dc)^2, using the MW in
  # each slice. The angular dependence of large molecules is left out.
  mals_base <- profiles$scattering / 100000 * dn_dc^2

  # Apply inter-detector delays
  # RI is reference (no delay)
  ri_signal <- ri_base
  uv_signal <- apply_delay(
    uv_base,
    time_points,
    delay_times["uv"]
  )
  mals_signal <- apply_delay(
    mals_base,
    time_points,
    delay_times["mals"]
  )

  # Add baseline drift
  ri_signal <- add_drift(ri_signal, time_points, baseline_drift * dn_dc)
  uv_signal <- add_drift(
    uv_signal,
    time_points,
    baseline_drift * max(ext_coef, 0.1)
  )
  mals_signal <- add_drift(mals_signal, time_points, baseline_drift * dn_dc^2)

  # Add noise
  ri_signal <- add_noise(ri_signal, noise_levels["ri"])
  uv_signal <- add_noise(uv_signal, noise_levels["uv"])
  mals_signal <- add_noise(mals_signal, noise_levels["mals"])

  # Keep the readings below zero. Cutting them off would raise the baseline.
  tibble(
    sample_id = sample_id,
    elution_time = time_points,
    ri_signal = signif(ri_signal, 6),
    uv_signal = signif(uv_signal, 6),
    mals_signal = signif(mals_signal, 6)
  )
}

# Generate data for all samples
chromatograms <- samples |>
  split(seq_len(nrow(samples))) |>
  map(generate_chromatogram, time_points = time_points) |>
  bind_rows()

# Join with sample metadata
sec_triple_detect <- chromatograms |>
  left_join(
    select(
      samples,
      sample_id,
      sample_type,
      polymer_type,
      known_mw,
      known_dispersity,
      dn_dc,
      extinction_coef
    ),
    by = "sample_id"
  ) |>
  select(
    sample_id,
    sample_type,
    polymer_type,
    elution_time,
    ri_signal,
    uv_signal,
    mals_signal,
    known_mw,
    known_dispersity,
    dn_dc,
    extinction_coef
  )

# -----------------------------------------------------------------------------
# Save Dataset
# -----------------------------------------------------------------------------

usethis::use_data(sec_triple_detect, overwrite = TRUE)

# Print summary
cat("\n=== sec_triple_detect Dataset ===\n")
cat("Samples:", nrow(samples), "\n")
cat("Time points per sample:", n_points, "\n")
cat("Total rows:", nrow(sec_triple_detect), "\n")
cat("\nSample types:\n")
print(table(samples$sample_type))
cat("\nPolymer types:\n")
print(table(samples$polymer_type))
cat("\nColumn names:\n")
print(names(sec_triple_detect))
