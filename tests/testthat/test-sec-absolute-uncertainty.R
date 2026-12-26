test_that("step_sec_mw_averages propagates absolute MALS dn/dc and calibration uncertainty with exact RI coupling", {
  angles <- c(45, 90, 135)
  col_names <- paste0("ls_", angles)
  elution <- seq(5, 13, by = 0.05)

  true_mw <- 10^(6.5 - 0.15 * elution)
  true_rg_cm <- (0.014 * true_mw^0.588) * 1e-7
  conc_g_ml <- 0.001 * exp(-0.5 * ((elution - 9.0) / 0.5)^2)

  dn_dc <- 0.185
  n0 <- 1.407
  wl_nm <- 658
  wl_cm <- wl_nm * 1e-7
  K <- 4 * pi^2 * n0^2 * dn_dc^2 / (6.02214076e23 * wl_cm^4)

  debye_P <- function(rg_cm, angle_deg) {
    q <- 4 * pi * n0 / wl_cm * sin(angle_deg * pi / 360)
    x <- (q * rg_cm)^2
    ifelse(x < 1e-3, 1 - x / 3 + x^2 / 12, 2 * (exp(-x) - 1 + x) / x^2)
  }

  df <- tibble::tibble(sample_id = "s1")
  df$conc <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, conc_g_ml * 1000)
  ))
  for (j in seq_along(angles)) {
    r_sig <- K * conc_g_ml * true_mw * debye_P(true_rg_cm, angles[j])
    df[[col_names[j]]] <- measure::new_measure_list(list(
      measure::new_measure_tbl(elution, r_sig)
    ))
  }

  run_unc <- function(dn_dc_in_conc) {
    recipes::recipe(~., data = df) |>
      step_sec_mals(
        mals_col = col_names,
        concentration_col = "conc",
        concentration_unit = "mg/mL",
        dn_dc = dn_dc,
        wavelength = wl_nm,
        solvent_ri = n0,
        angles = angles,
        formalism = "berry",
        calibration_constant = 1.0,
        dn_dc_rel_error = 0.03,
        calibration_constant_rel_error = 0.02,
        dn_dc_in_concentration = dn_dc_in_conc,
        output_mw = "mw_mals"
      ) |>
      step_sec_mw_averages(
        measures = "conc",
        mw_col = "mw_mals",
        integration_range = c(7.5, 10.5),
        include_uncertainty = TRUE
      ) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  }

  # Independent concentration (e.g. UV / injected mass): sensitivity to dn/dc = 2
  # Combined systematic relative uncertainty = sqrt((2*0.03)^2 + 0.02^2) = 0.06325
  out_indep <- run_unc(FALSE)
  rel_mw_indep <- out_indep$mw_mw_uncertainty / out_indep$mw_mw
  expect_equal(rel_mw_indep, sqrt((2 * 0.03)^2 + 0.02^2), tolerance = 0.05)

  # Calibrated RI sharing dn/dc: sensitivity to dn/dc = 1
  # Combined systematic relative uncertainty = sqrt(0.03^2 + 0.02^2) = 0.03606
  out_ri <- run_unc(TRUE)
  rel_mw_ri <- out_ri$mw_mw_uncertainty / out_ri$mw_mw
  expect_equal(rel_mw_ri, sqrt(0.03^2 + 0.02^2), tolerance = 0.05)

  # Shared multiplicative calibration error MUST cancel in dispersity!
  expect_lt(out_indep$mw_dispersity_uncertainty / out_indep$mw_dispersity, 0.01)
  expect_lt(out_ri$mw_dispersity_uncertainty / out_ri$mw_dispersity, 0.01)
})

test_that("measure_sec_uncertainty_budget and detector calibration uncertainty propagate cleanly", {
  bud_indep <- measure_sec_uncertainty_budget(
    dn_dc_rel_error = 0.02,
    calibration_constant_rel_error = 0.015,
    injection_mass_rel_error = 0.01,
    random_mw_rel_error = 0.005,
    dn_dc_in_concentration = FALSE
  )
  expect_s3_class(bud_indep, "sec_uncertainty_budget")
  expect_equal(bud_indep$sensitivity[1], 2)
  expected_comb <- sqrt(0.04^2 + 0.015^2 + 0.01^2 + 0.005^2)
  expect_equal(
    bud_indep$relative_mw_contribution[bud_indep$source == "combined"],
    expected_comb,
    tolerance = 1e-12
  )
  expect_equal(
    sum(bud_indep$variance_share_pct[bud_indep$source != "combined"]),
    100,
    tolerance = 1e-10
  )

  # Detector calibration object propagates standard uncertainties automatically
  elution <- seq(5, 13, by = 0.05)
  peak <- exp(-0.5 * ((elution - 9.0) / 0.25)^2)
  df <- tibble::tibble(sample_id = "std")
  df$ri <- measure::new_measure_list(list(measure::new_measure_tbl(
    elution,
    peak
  )))
  df$rals <- measure::new_measure_list(list(measure::new_measure_tbl(
    elution,
    peak * 0.5
  )))

  cal <- measure_sec_detector_calibration(
    df,
    ri_col = "ri",
    scattering_cols = c(rals = "rals"),
    angles = c(rals = 90),
    injection_mass = 0.2,
    mw = 70000,
    dn_dc = 0.185,
    standard_mw_rel_error = 0.02,
    standard_mass_rel_error = 0.03,
    standard_dn_dc_rel_error = 0.01
  )
  # Standard mass cancels in ls_over_ri_rel_error, stays in ls_rel_error!
  expect_equal(
    cal$uncertainty$ls_over_ri_rel_error,
    sqrt(0.02^2 + 0.01^2),
    tolerance = 1e-12
  )
  expect_equal(
    cal$uncertainty$ls_rel_error,
    sqrt(0.02^2 + 0.03^2 + 0.02^2),
    tolerance = 1e-12
  )
})

test_that("random scattering SE propagates in calibrated single-angle MALS and aggregates by reading at interpolated bounds", {
  elution <- seq(5, 13, by = 0.05)
  true_mw <- 10^(5.8 - 0.12 * elution)
  conc_g_ml <- 0.001 * exp(-0.5 * ((elution - 9.0) / 0.45)^2)
  dn_dc <- 0.185
  n0 <- 1.407
  wl_cm <- 658e-7
  K <- 4 * pi^2 * n0^2 * dn_dc^2 / (6.02214076e23 * wl_cm^4)
  r_clean <- K * conc_g_ml * true_mw
  set.seed(42)
  r_noisy <- r_clean + stats::rnorm(length(elution), 0, 0.02 * max(r_clean))

  df <- tibble::tibble(sample_id = "s1")
  df$conc <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, conc_g_ml * 1000)
  ))
  df$ls90 <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, r_noisy)
  ))

  out <- recipes::recipe(~., data = df) |>
    step_sec_mals(
      mals_col = "ls90",
      concentration_col = "conc",
      concentration_unit = "mg/mL",
      dn_dc = dn_dc,
      wavelength = 658,
      solvent_ri = n0,
      angles = 90,
      calibration_constant = 1.0,
      output_mw = "mw_mals"
    ) |>
    step_sec_mw_averages(
      measures = "conc",
      mw_col = "mw_mals",
      # Half-grid bounds force boundary interpolation across readings
      integration_range = c(8.025, 9.975),
      include_uncertainty = TRUE
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  expect_gt(out$mw_mw_uncertainty, 0)
  expect_gt(out$mw_dispersity_uncertainty, 0)
})
