# ==============================================================================
# Elution profiles for the synthetic polymer chromatograms
#
# The data-raw generators source this file, from the package root. It builds each
# trace from the molecular weights listed beside it, so a calculation on the
# trace should return those values.
# ==============================================================================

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
  reach <- ceiling(8 * sigma / step)
  kernel <- dnorm(step * (-reach:reach), sd = sigma) * step
  convolve(signal, kernel, type = "open")[reach + seq_along(signal)]
}

# Concentration, and concentration times MW and times intrinsic viscosity, at
# evenly spaced elution times. The viscosity has an arbitrary scale.
#
# Each component has a log-normal mass distribution. Its two parameters follow
# from Mw and the dispersity: var(ln M) = ln(Mw / Mn), mean(ln M) = ln(Mw) -
# var / 2. Give several values of `mw` and `dispersity` for a mixture, with the
# mass fractions in `fraction`. Each slice mixes the species that broadening
# brings together, so light scattering sees their summed concentration times MW.
#
# `branching_index` is g', the intrinsic viscosity over that of a linear chain of
# the same MW. SEC separates by MW times intrinsic viscosity, and intrinsic
# viscosity goes as MW^mh_exponent. So a chain of a given MW elutes with linear
# chains that are lighter by a factor of g'^(1 / (1 + mh_exponent)).
elution_profile <- function(
  time,
  mw,
  dispersity,
  fraction = 1,
  branching_index = 1,
  mh_exponent = 0.7
) {
  log_mw <- time_to_log_mw(time) *
    log(10) -
    log(branching_index) / (1 + mh_exponent)
  step <- diff(log_mw)
  step <- abs(c(step, step[length(step)]))

  mass <- 0
  for (i in seq_along(mw)) {
    variance <- log(dispersity[i])
    center <- log(mw[i]) - variance / 2
    mass <- mass +
      rep_len(fraction, length(mw))[i] *
        dnorm(log_mw, center, sqrt(variance)) *
        step
  }

  list(
    concentration = broaden(mass, time),
    scattering = broaden(mass * exp(log_mw), time),
    viscosity = broaden(mass * exp(mh_exponent * log_mw), time)
  )
}
