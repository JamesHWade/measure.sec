# Polymers with known answers for triple detection. Coil sizes follow the
# measured law for polystyrene in good solvents and not the viscosity relation
# that the package uses, so the size correction is tested independently.

td_volume <- seq(8, 20, by = 1 / 100)
td_optics <- list(solvent_ri = 1.405, dn_dc = 0.185, laser_wavelength = 670)
td_k <- function() {
  4 *
    pi^2 *
    td_optics$solvent_ri^2 *
    td_optics$dn_dc^2 /
    (6.02214076e23 * (td_optics$laser_wavelength * 1e-7)^4)
}
td_log_mw <- function(volume) 12.2 - 0.55 * volume
td_iv <- function(mw) 0.0141 * mw^0.7 # mL/g
td_rg <- function(mw) 0.0121 * mw^0.595 * 1e-7 # cm

td_blur <- function(value, sigma, step) {
  if (sigma == 0) {
    return(value)
  }
  k <- seq(-ceiling(5 * sigma / step), ceiling(5 * sigma / step))
  w <- stats::dnorm(k * step, sd = sigma)
  n <- length(value)
  pad <- rep(0, length(k) %/% 2)
  out <- stats::filter(c(pad, value, pad), w / sum(w))
  as.numeric(out[length(pad) + seq_len(n)])
}

# One injection of `mass` g: refractive index change, excess Rayleigh ratios at
# 90 and 7 degrees, and specific viscosity.
td_run <- function(
  mw,
  dispersity,
  fraction = 1,
  mass = 2e-4,
  noise = 0,
  delay = c(ls = 0, visc = 0),
  sigma = c(ri = 0, ls = 0, visc = 0),
  second_virial = 0
) {
  step <- td_volume[2] - td_volume[1]
  volume <- seq(6, 22, by = step)
  m <- 10^td_log_mw(volume)
  share <- 0
  for (i in seq_along(mw)) {
    s <- sqrt(log(dispersity[i]))
    share <- share +
      fraction[i] *
        stats::dnorm(log(m), log(mw[i]) - s^2 / 2, s) *
        0.55 *
        log(10)
  }
  conc <- mass * share / sum(fraction)
  rayleigh <- function(angle) {
    q <- 4 * pi * 1.405 / 670e-7 * sin(angle * pi / 360)
    x <- (q * td_rg(m))^2
    p <- 2 * (exp(-x) - 1 + x) / x^2
    k <- td_k()
    k * conc * m * p / (1 + 2 * second_virial * conc * m * p)
  }
  # Solomon-Ciuta holds for a Huggins constant of about 1/3.
  product <- td_iv(m) * conc
  signals <- list(
    ri = conc * td_optics$dn_dc,
    rals = rayleigh(90),
    lals = rayleigh(7),
    sp = product + product^2 / 3
  )
  widths <- sigma[c("ri", "ls", "ls", "visc")]
  delays <- c(0, delay[["ls"]], delay[["ls"]], delay[["visc"]])
  out <- Map(
    function(y, s, d) {
      y <- td_blur(y, s, step)
      y <- stats::approx(volume + d, y, td_volume, rule = 2)$y
      y + stats::rnorm(length(y), sd = noise * max(y))
    },
    signals,
    widths,
    delays
  )
  w <- conc / sum(conc)
  attr(out, "truth") <- c(
    mn = 1 / sum(w / m),
    mw = sum(w * m),
    mz = sum(w * m^2) / sum(w * m),
    iv = sum(w * td_iv(m)) / 100
  )
  out
}

td_data <- function(runs) {
  data <- tibble::tibble(sample_id = paste0("s", seq_along(runs)))
  for (name in names(runs[[1]])) {
    data[[name]] <- measure::new_measure_list(lapply(runs, function(run) {
      measure::new_measure_tbl(location = td_volume, value = run[[name]])
    }))
  }
  data
}

td_recipe <- function(
  data,
  scattering_cols = c(rals = "rals", lals = "lals"),
  constants = c(ri = 1, rals = 1, lals = 1),
  prepare = identity,
  ...
) {
  recipes::recipe(~., data = data) |>
    recipes::update_role(sample_id, new_role = "id") |>
    prepare() |>
    step_sec_ri(
      measures = "ri",
      dn_dc = td_optics$dn_dc,
      instrument_constant = constants[["ri"]]
    ) |>
    step_sec_integration_window(measures = "ri") |>
    step_sec_triple_detection(
      scattering_cols = scattering_cols,
      visc_col = "sp",
      dn_dc = td_optics$dn_dc,
      calibration_constants = constants,
      ...
    ) |>
    step_sec_mw_averages(measures = "ri", mw_col = "mw_triple")
}

td_bake <- function(...) {
  suppressWarnings(
    td_recipe(...) |> recipes::prep() |> recipes::bake(new_data = NULL)
  )
}

td_error <- function(baked, truth, i = 1) {
  c(
    mn = baked$mw_mn[i] / truth[["mn"]],
    mw = baked$mw_mw[i] / truth[["mw"]],
    mz = baked$mw_mz[i] / truth[["mz"]]
  ) -
    1
}
