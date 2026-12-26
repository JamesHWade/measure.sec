test_that("multi-angle MALS recovers exact Mw and Rg across Zimm, Debye, and Berry formalisms", {
  # Simulate a 7-angle Wyatt DAWN-style MALS chromatogram of a polydisperse random coil
  angles <- c(28, 45, 65, 90, 115, 135, 152)
  col_names <- paste0("ls_", angles)
  elution <- seq(5, 15, by = 0.05)

  # Known log-linear molar mass profile + Flory random-coil scaling Rg = 0.014 * M^0.588 (nm)
  log10_mw <- 7.5 - 0.25 * elution
  true_mw <- 10^log10_mw
  true_rg_nm <- 0.014 * true_mw^0.588
  true_rg_cm <- true_rg_nm * 1e-7

  # Concentration peak centered at 10 mL (Mw ~ 1e5, Rg ~ 12 nm) and a larger polymer at 7.5 mL (Mw ~ 4.2e5, Rg ~ 28 nm)
  conc_g_ml <- 0.001 * exp(-0.5 * ((elution - 7.5) / 0.55)^2)

  dn_dc <- 0.185
  n0 <- 1.407
  wl_nm <- 658
  wl_cm <- wl_nm * 1e-7
  K <- 4 * pi^2 * n0^2 * dn_dc^2 / (6.02214076e23 * wl_cm^4)

  # Exact Debye coil form factor P(theta) = 2*(exp(-x) - 1 + x) / x^2
  debye_P <- function(rg_cm, angle_deg) {
    q <- 4 * pi * n0 / wl_cm * sin(angle_deg * pi / 360)
    x <- (q * rg_cm)^2
    ifelse(x < 1e-3, 1 - x / 3 + x^2 / 12, 2 * (exp(-x) - 1 + x) / x^2)
  }

  set.seed(7)
  df <- tibble::tibble(sample_id = "ps_coil")
  df$conc <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, conc_g_ml * 1000) # mg/mL
  ))
  for (j in seq_along(angles)) {
    r_sig <- K * conc_g_ml * true_mw * debye_P(true_rg_cm, angles[j])
    df[[col_names[j]]] <- measure::new_measure_list(list(
      measure::new_measure_tbl(elution, r_sig)
    ))
  }

  for (form in c("zimm", "debye", "berry")) {
    rec <- recipes::recipe(~., data = df) |>
      step_sec_mals(
        mals_col = col_names,
        concentration_col = "conc",
        concentration_unit = "mg/mL",
        dn_dc = dn_dc,
        wavelength = wl_nm,
        solvent_ri = n0,
        angles = angles,
        formalism = form,
        fit_order = 2L,
        calibration_constant = 1.0,
        output_mw = "mw_mals",
        output_rg = "rg_mals",
        output_summary = ".mals_summary"
      ) |>
      recipes::prep()
    out <- recipes::bake(rec, new_data = NULL)

    mw_est <- out$mw_mals[[1]]$value
    rg_est <- out$rg_mals[[1]]$value
    core <- abs(elution - 7.5) <= 0.7

    expect_equal(mw_est[core], true_mw[core], tolerance = 0.01)
    expect_equal(rg_est[core], true_rg_nm[core], tolerance = 0.02)
    expect_gt(out$.mals_summary[[1]]$angular_r2_median, 0.999)
  }

  # Conformation plot recovers exact Flory scaling exponent nu = 0.588
  rec_berry <- recipes::recipe(~., data = df) |>
    step_sec_mals(
      mals_col = col_names,
      concentration_col = "conc",
      concentration_unit = "mg/mL",
      dn_dc = dn_dc,
      wavelength = wl_nm,
      solvent_ri = n0,
      angles = angles,
      formalism = "berry",
      fit_order = 2L,
      calibration_constant = 1.0,
      output_mw = "mw_mals",
      output_rg = "rg_mals"
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  conf <- measure_sec_conformation(
    rec_berry,
    mw_col = "mw_mals",
    rg_col = "rg_mals",
    concentration_col = "conc"
  )
  expect_s3_class(conf, "sec_conformation")
  expect_equal(conf$slope[1], 0.588, tolerance = 0.01)
  expect_equal(conf$regime[1], "random_coil")
})

test_that("Berry formalism outperforms linear Zimm on ultra-large polymers and handles dust spikes and isotropic polymers", {
  angles <- c(25, 40, 60, 80, 100, 120, 140, 160)
  col_names <- paste0("ls_", angles)
  elution <- seq(5, 11, by = 0.05)

  # Large polymer: Mw = 2e6 g/mol, Rg = 90 nm
  true_mw <- rep(2e6, length(elution))
  true_rg_nm <- rep(90, length(elution))
  true_rg_cm <- true_rg_nm * 1e-7
  conc_g_ml <- 0.0005 * exp(-0.5 * ((elution - 8.0) / 0.4)^2)

  dn_dc <- 0.185
  n0 <- 1.407
  wl_nm <- 658
  wl_cm <- wl_nm * 1e-7
  K <- 4 * pi^2 * n0^2 * dn_dc^2 / (6.02214076e23 * wl_cm^4)

  debye_P <- function(rg_cm, angle_deg) {
    q <- 4 * pi * n0 / wl_cm * sin(angle_deg * pi / 360)
    x <- (q * rg_cm)^2
    2 * (exp(-x) - 1 + x) / x^2
  }

  df <- tibble::tibble(sample_id = "large_coil")
  df$conc <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, conc_g_ml * 1000)
  ))
  for (j in seq_along(angles)) {
    r_sig <- K * conc_g_ml * true_mw * debye_P(true_rg_cm, angles[j])
    df[[col_names[j]]] <- measure::new_measure_list(list(
      measure::new_measure_tbl(elution, r_sig)
    ))
  }

  # Compare linear Zimm vs linear Berry on Rg = 90 nm coil
  fit_form <- function(form, reject = FALSE, dat = df) {
    recipes::recipe(~., data = dat) |>
      step_sec_mals(
        mals_col = col_names,
        concentration_col = "conc",
        concentration_unit = "mg/mL",
        dn_dc = dn_dc,
        wavelength = wl_nm,
        solvent_ri = n0,
        angles = angles,
        formalism = form,
        fit_order = 1L,
        calibration_constant = 1.0,
        output_mw = "mw_mals",
        output_rg = "rg_mals",
        output_summary = ".mals_summary",
        reject_outliers = reject
      ) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  }

  out_zimm <- fit_form("zimm")
  out_berry <- fit_form("berry")
  apex <- which.min(abs(elution - 8.0))
  err_zimm <- abs(out_zimm$mw_mals[[1]]$value[apex] - 2e6) / 2e6
  err_berry <- abs(out_berry$mw_mals[[1]]$value[apex] - 2e6) / 2e6
  expect_lt(err_berry, err_zimm)
  expect_lt(err_berry, 0.05)

  # Inject a 10x dust spike into the lowest angle at the apex and verify rejection
  df_dust <- df
  dust_vals <- df_dust[[col_names[1]]][[1]]$value
  dust_vals[apex] <- dust_vals[apex] * 10
  df_dust[[col_names[1]]] <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, dust_vals)
  ))
  out_clean <- fit_form("berry", reject = TRUE, dat = df_dust)
  expect_gt(out_clean$.mals_summary[[1]]$n_outlier_angles, 0L)
  expect_lt(abs(out_clean$mw_mals[[1]]$value[apex] - 2e6) / 2e6, 0.06)

  # Isotropic small standard + photodiode normalization recovery
  true_gains <- c(0.72, 0.88, 1.15, 1.00, 0.91, 1.24, 0.65, 0.80)
  angles_norm <- c(25, 45, 65, 90, 115, 135, 150, 165)
  norm_cols <- paste0("ls_", angles_norm)
  df_iso <- tibble::tibble(sample_id = "iso_std")
  base_peak <- exp(-0.5 * ((elution - 8.0) / 0.3)^2)
  for (j in seq_along(angles_norm)) {
    df_iso[[norm_cols[j]]] <- measure::new_measure_list(list(
      measure::new_measure_tbl(elution, base_peak * true_gains[j])
    ))
  }
  norm_res <- measure_sec_mals_normalize(
    df_iso,
    mals_cols = norm_cols,
    angles = angles_norm,
    reference_angle = 90
  )
  expect_s3_class(norm_res, "sec_mals_normalization")
  expect_equal(unname(norm_res$factors), 1 / true_gains, tolerance = 1e-6)
})

test_that("measure_sec_resolution respects width_type = 'half_height' for USP", {
  rs_hh <- measure_sec_resolution(
    retention_1 = 8.0,
    retention_2 = 10.0,
    width_1 = 0.5,
    width_2 = 0.5,
    width_type = "half_height",
    method = "usp"
  )
  expect_equal(rs_hh, 1.18 * 2 / 1.0, tolerance = 1e-10)
})
