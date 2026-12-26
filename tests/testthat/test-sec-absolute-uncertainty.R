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

test_that("triple detection propagates scattering errors through iterative size correction", {
  elution <- seq(5, 13, by = 0.05)
  conc_g_ml <- 0.0005 * exp(-0.5 * ((elution - 9.0) / 0.5)^2)
  # Large polymer so q^2 * Rg^2 ~ 1 at 90 degrees
  true_mw <- rep(1.5e6, length(elution))
  true_iv_ml_g <- rep(400, length(elution)) # 4 dL/g
  dn_dc <- 0.185
  n0 <- 1.407
  wl_nm <- 658
  wl_cm <- wl_nm * 1e-7
  K <- 4 * pi^2 * n0^2 * dn_dc^2 / (6.02214076e23 * wl_cm^4)

  rg_cm <- .sec_flory_fox_rg(true_mw, true_iv_ml_g, 0.7, 2.55e23)
  q90 <- 4 * pi * n0 / wl_cm * sin(90 * pi / 360)
  x90 <- (q90 * rg_cm[1])^2
  expect_gt(x90, 0.8)

  p90 <- .sec_form_factor(rg_cm, 90, n0, wl_cm)
  r_clean <- K * conc_g_ml * true_mw * p90
  sp_clean <- true_iv_ml_g * conc_g_ml

  # Numerical sensitivity d(log M) / d(log R) of .sec_solve_molar_mass() at peak apex
  eps <- 1e-4
  peak_idx <- which.max(conc_g_ml)
  sol_hi <- .sec_solve_molar_mass(
    rayleigh = list(r_clean * (1 + eps)),
    angle = 90,
    noise = 1e-12,
    concentration = conc_g_ml,
    optical_constant = K,
    iv = true_iv_ml_g,
    solvent_ri = n0,
    wavelength_cm = wl_cm
  )
  sol_lo <- .sec_solve_molar_mass(
    rayleigh = list(r_clean * (1 - eps)),
    angle = 90,
    noise = 1e-12,
    concentration = conc_g_ml,
    optical_constant = K,
    iv = true_iv_ml_g,
    solvent_ri = n0,
    wavelength_cm = wl_cm
  )
  num_sens <- (log(sol_hi$mw[peak_idx]) - log(sol_lo$mw[peak_idx])) / (2 * eps)
  expect_gt(num_sens, 1.15)

  # Add known scattering noise and verify scatter_rel_se reflects size amplification
  set.seed(123)
  noise_sd <- 0.015 * max(r_clean)
  r_noisy <- r_clean + stats::rnorm(length(elution), 0, noise_sd)
  slices <- .sec_scattering_slices(
    location = elution,
    concentration = conc_g_ml,
    rayleigh = list(rals = r_noisy),
    angle = 90,
    optical_constant = K,
    specific_viscosity = sp_clean,
    window = c(8.0, 10.0),
    solvent_ri = n0,
    wavelength_cm = wl_cm,
    single_point = FALSE
  )
  raw_rel_se <- .sec_reading_sd(r_noisy) / r_clean[peak_idx]
  expect_equal(
    slices$scatter_rel_se[peak_idx] / raw_rel_se,
    num_sens,
    tolerance = 0.08
  )
})

test_that("detector calibration propagates standard virial correction into ls_over_ri_rel_error", {
  elution <- seq(5, 13, by = 0.05)
  # Uniform boxcar peak with 2 * A2 * c * M = 0.5
  in_peak <- elution >= 8.0 & elution <= 10.0
  peak_width_ml <- sum(.sec_segment_widths(elution)[in_peak])
  c_g_ml <- ifelse(in_peak, 0.002, 0)
  mw_std <- 1e5
  a2_std <- 0.5 / (2 * 0.002 * mw_std) # exact 2 * A2 * c * M = 0.5
  inj_mass_mg <- 0.002 * peak_width_ml * 1000
  dn_dc <- 0.185
  n0 <- 1.405
  wl_nm <- 670
  K <- .optical_constant(dn_dc, n0, wl_nm)
  r_sig <- K * c_g_ml * mw_std / (1 + 2 * a2_std * c_g_ml * mw_std)

  df <- tibble::tibble(sample_id = "std")
  df$ri <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, c_g_ml * dn_dc)
  ))
  df$rals <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, r_sig)
  ))

  cal <- measure_sec_detector_calibration(
    df,
    ri_col = "ri",
    scattering_cols = c(rals = "rals"),
    angles = c(rals = 90),
    injection_mass = inj_mass_mg,
    mw = mw_std,
    dn_dc = dn_dc,
    laser_wavelength = wl_nm,
    solvent_ri = n0,
    second_virial = a2_std,
    window = c(8.0, 10.0),
    standard_mass_rel_error = 0.03
  )

  # Exact mass sensitivity of k_LS/k_RI is -0.5 / 1.5 = -1/3 -> 1% for 3% mass error
  expect_equal(cal$uncertainty$ls_over_ri_rel_error, 0.01, tolerance = 1e-4)
  # Exact mass sensitivity of k_LS is 1 / 1.5 = 2/3 -> 2% for 3% mass error
  expect_equal(cal$uncertainty$ls_rel_error, 0.02, tolerance = 1e-4)

  # Also verify against numerical finite differences for a Gaussian peak
  peak_g <- exp(-0.5 * ((elution - 9.0) / 0.35)^2)
  c_g <- 0.002 * peak_g
  inj_g <- sum(c_g * .sec_segment_widths(elution)) * 1000
  r_g <- K * c_g * mw_std / (1 + 2 * a2_std * c_g * mw_std)
  df_g <- tibble::tibble(sample_id = "std_g")
  df_g$ri <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, c_g * dn_dc)
  ))
  df_g$rals <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, r_g)
  ))
  run_cal <- function(m_mg, mass_err = 0) {
    measure_sec_detector_calibration(
      df_g,
      ri_col = "ri",
      scattering_cols = c(rals = "rals"),
      angles = c(rals = 90),
      injection_mass = m_mg,
      mw = mw_std,
      dn_dc = dn_dc,
      laser_wavelength = wl_nm,
      solvent_ri = n0,
      second_virial = a2_std,
      window = c(7.5, 10.5),
      standard_mass_rel_error = mass_err
    )
  }
  cal_g <- run_cal(inj_g, mass_err = 0.03)
  eps <- 1e-4
  cal_hi <- run_cal(inj_g * (1 + eps))
  cal_lo <- run_cal(inj_g * (1 - eps))
  num_ratio_sens <- (log(
    cal_hi$constants[["rals"]] / cal_hi$constants[["ri"]]
  ) -
    log(cal_lo$constants[["rals"]] / cal_lo$constants[["ri"]])) /
    (2 * eps)
  num_ls_sens <- (log(cal_hi$constants[["rals"]]) -
    log(cal_lo$constants[["rals"]])) /
    (2 * eps)
  expect_equal(
    cal_g$uncertainty$ls_over_ri_rel_error,
    abs(num_ratio_sens) * 0.03,
    tolerance = 1e-4
  )
  expect_equal(
    cal_g$uncertainty$ls_rel_error,
    abs(num_ls_sens) * 0.03,
    tolerance = 1e-4
  )
})

test_that("triple detection propagates viscometer calibration uncertainty and filled-IV noise into MW uncertainty", {
  elution <- seq(5, 13, by = 0.05)
  dn_dc <- 0.185
  n0 <- 1.407
  wl_nm <- 658
  wl_cm <- wl_nm * 1e-7
  K <- .optical_constant(dn_dc, n0, wl_nm)

  # Small calibration standard (negligible Rg) with 5% standard IV error only
  peak_std <- exp(-0.5 * ((elution - 9.0) / 0.25)^2)
  c_std <- 0.0005 * peak_std
  inj_std <- sum(c_std * .sec_segment_widths(elution)) * 1000
  mw_std <- 30000
  iv_std_dl_g <- 0.15
  sp_std <- iv_std_dl_g * 100 * c_std
  df_std <- tibble::tibble(sample_id = "std")
  df_std$ri <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, c_std * dn_dc)
  ))
  df_std$rals <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, K * c_std * mw_std)
  ))
  df_std$visc <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, sp_std)
  ))
  cal <- measure_sec_detector_calibration(
    df_std,
    ri_col = "ri",
    scattering_cols = c(rals = "rals"),
    visc_col = "visc",
    angles = c(rals = 90),
    injection_mass = inj_std,
    mw = mw_std,
    intrinsic_visc = iv_std_dl_g,
    dn_dc = dn_dc,
    laser_wavelength = wl_nm,
    solvent_ri = n0,
    standard_iv_rel_error = 0.05
  )

  # Large sample with q^2 * Rg^2 ~ 1 at 90 degrees
  conc_g_ml <- 0.0003 * exp(-0.5 * ((elution - 9.0) / 0.5)^2)
  true_mw <- rep(1.3e6, length(elution))
  true_iv_ml_g <- rep(380, length(elution))
  rg_cm <- .sec_flory_fox_rg(true_mw, true_iv_ml_g, 0.7, 2.55e23)
  p90 <- .sec_form_factor(rg_cm, 90, n0, wl_cm)
  r_sample <- K * conc_g_ml * true_mw * p90
  sp_sample <- true_iv_ml_g * conc_g_ml

  df_samp <- tibble::tibble(sample_id = "large")
  df_samp$conc <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, conc_g_ml * 1000)
  ))
  df_samp$rals <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, r_sample / cal$constants[["rals"]])
  ))
  df_samp$visc <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, sp_sample / cal$constants[["viscometer"]])
  ))

  out <- recipes::recipe(~., data = df_samp) |>
    step_sec_triple_detection(
      concentration_col = "conc",
      scattering_cols = c(rals = "rals"),
      visc_col = "visc",
      dn_dc = dn_dc,
      calibration_constants = cal,
      angles = c(rals = 90),
      laser_wavelength = wl_nm,
      solvent_ri = n0,
      concentration_unit = "mg/mL",
      dn_dc_in_concentration = TRUE,
      output_mw = "mw_td"
    ) |>
    step_sec_mw_averages(
      measures = "conc",
      mw_col = "mw_td",
      integration_range = c(8.0, 10.0),
      include_uncertainty = TRUE
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  # Expected sensitivity |beta / (1 + beta)| * 0.05 (~1.1% at q^2 Rg^2 ~ 1)
  beta_val <- .sec_form_factor_dlog_dlog_mw(rg_cm[1], 90, n0, wl_cm)
  expected_rel <- abs(beta_val / (1 + beta_val)) * 0.05
  expect_gt(expected_rel, 0.008)
  expect_equal(
    out$mw_mw_uncertainty / out$mw_mw,
    expected_rel,
    tolerance = 0.08
  )

  # Filled-IV readings inside mw_trusted propagate trusted-IV viscometer noise
  set.seed(77)
  sp_noisy <- sp_sample +
    stats::rnorm(length(elution), 0, 0.05 * max(sp_sample))
  df_vnoise <- df_samp
  df_vnoise$visc <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, sp_noisy)
  ))
  out_vnoise <- recipes::recipe(~., data = df_vnoise) |>
    step_sec_triple_detection(
      concentration_col = "conc",
      scattering_cols = c(rals = "rals"),
      visc_col = "visc",
      dn_dc = dn_dc,
      calibration_constants = c(rals = cal$constants[["rals"]], viscometer = 1),
      angles = c(rals = 90),
      laser_wavelength = wl_nm,
      solvent_ri = n0,
      concentration_unit = "mg/mL",
      output_mw = "mw_td"
    ) |>
    step_sec_mw_averages(
      measures = "conc",
      mw_col = "mw_td",
      integration_range = c(7.5, 10.5),
      include_uncertainty = TRUE
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  expect_gt(out_vnoise$mw_mw_uncertainty / out_vnoise$mw_mw, 0.001)

  # Sample Solomon-Ciuta calibration sensitivity at u = 1 (~0.815)
  sp_high <- rep(1.0, length(elution)) * exp(-0.5 * ((elution - 9.0) / 0.5)^2)
  # Check at apex where u = 1.0 exactly:
  u1 <- 1.0
  expected_phi1 <- u1^2 / ((1 + u1) * 2 * (u1 - log1p(u1)))
  slices_u1 <- .sec_scattering_slices(
    location = elution,
    concentration = conc_g_ml,
    rayleigh = list(rals = r_sample),
    angle = 90,
    optical_constant = K,
    specific_viscosity = sp_high,
    window = c(8.0, 10.0),
    solvent_ri = n0,
    wavelength_cm = wl_cm,
    single_point = TRUE
  )
  expect_equal(
    slices_u1$visc_cal_phi[which.max(sp_high)],
    expected_phi1,
    tolerance = 1e-6
  )

  # Multi-angle calibration preserves per-detector sensitivities when subsetting
  mw_big_std <- 1.2e6
  iv_big_dl_g <- 3.5
  rg_big <- .sec_flory_fox_rg(mw_big_std, iv_big_dl_g * 100, 0.7, 2.55e23)
  df_mcal <- tibble::tibble(sample_id = "big_std")
  df_mcal$ri <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, c_std * dn_dc)
  ))
  df_mcal$lals <- measure::new_measure_list(list(
    measure::new_measure_tbl(
      elution,
      K * c_std * mw_big_std * .sec_form_factor(rg_big, 7, n0, wl_cm)
    )
  ))
  df_mcal$rals <- measure::new_measure_list(list(
    measure::new_measure_tbl(
      elution,
      K * c_std * mw_big_std * .sec_form_factor(rg_big, 90, n0, wl_cm)
    )
  ))
  cal_multi <- measure_sec_detector_calibration(
    df_mcal,
    ri_col = "ri",
    scattering_cols = c(lals = "lals", rals = "rals"),
    angles = c(lals = 7, rals = 90),
    injection_mass = inj_std,
    mw = mw_big_std,
    intrinsic_visc = iv_big_dl_g,
    dn_dc = dn_dc,
    laser_wavelength = wl_nm,
    solvent_ri = n0,
    standard_mw_rel_error = 0.02
  )
  expect_equal(names(cal_multi$uncertainty$sensitivities$mw), c("lals", "rals"))
  expect_gt(
    cal_multi$uncertainty$sensitivities$mw[["lals"]],
    cal_multi$uncertainty$sensitivities$mw[["rals"]] + 0.1
  )

  # Filtered/correlated scattering noise uses .sec_effective_noise() for averaging
  # so reported Mw uncertainty reflects slow correlated noise rather than shrinking
  # artificially with oversampling.
  set.seed(99)
  el_dense <- seq(5, 13, by = 0.01)
  c_dense <- 0.001 * exp(-0.5 * ((el_dense - 9.0) / 0.5)^2)
  r_clean_d <- K * c_dense * 1e5
  raw_w <- stats::rnorm(length(el_dense), 0, 0.03 * max(r_clean_d))
  filt_noise <- as.numeric(stats::filter(raw_w, rep(1 / 15, 15), sides = 2))
  filt_noise[is.na(filt_noise)] <- 0
  r_filt <- r_clean_d + filt_noise
  # Compare effective noise vs point-to-point reading SD on the filtered signal
  expect_gt(.sec_effective_noise(r_filt), 1.5 * .sec_reading_sd(r_filt))
  sl_filt <- .sec_scattering_slices(
    location = el_dense,
    concentration = c_dense,
    rayleigh = list(rals = r_filt),
    angle = 90,
    optical_constant = K,
    window = c(8.0, 10.0),
    solvent_ri = n0,
    wavelength_cm = wl_cm
  )
  pk_d <- which.max(c_dense)
  expect_gt(
    sl_filt$scatter_rel_se[pk_d],
    1.5 * (.sec_reading_sd(r_filt) / r_clean_d[pk_d])
  )
})
