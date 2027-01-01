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

  for (virial in c(0, 0.0001)) {
    for (coupled in c(FALSE, TRUE)) {
      out <- recipes::recipe(~., data = df) |>
        step_sec_mals(
          mals_col = col_names,
          concentration_col = "conc",
          concentration_unit = "mg/mL",
          dn_dc = dn_dc,
          wavelength = wl_nm,
          solvent_ri = n0,
          angles = angles,
          formalism = "berry",
          calibration_constant = 1,
          second_virial = virial,
          output_mw = "mass",
          dn_dc_in_concentration = coupled,
          dn_dc_rel_error = 0.03,
          calibration_constant_rel_error = 0.02
        ) |>
        step_sec_mw_averages(
          measures = "conc",
          mw_col = "mass",
          include_uncertainty = TRUE,
          include_budget = TRUE,
          integration_range = c(6, 9)
        ) |>
        recipes::prep() |>
        recipes::bake(new_data = NULL)
      budget <- out$mw_uncertainty_budget[[1]]
      u <- budget$relative_mw_contribution
      expect_equal(u[5], out$mw_mw_uncertainty / out$mw_mw)
      expect_equal(u[5]^2, sum(u[1:4]^2))
      expect_gt(u[4], 0)
      expect_equal(budget$cancels_in_dispersity[2], virial == 0)
      if (virial == 0) expect_equal(u[1], if (coupled) 0.03 else 0.06)
    }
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

test_that("single-angle step_sec_mals honors second_virial and measure_sec_conformation handles constant MW", {
  elution <- seq(5, 13, by = 0.05)
  conc_g_ml <- 0.002 * exp(-0.5 * ((elution - 9.0) / 0.4)^2)
  true_mw <- 1e5
  a2 <- 2e-3
  dn_dc <- 0.185
  n0 <- 1.407
  wl_cm <- 658e-7
  K <- 4 * pi^2 * n0^2 * dn_dc^2 / (6.02214076e23 * wl_cm^4)
  # R = K * c / (1/M + 2*A2*c)
  rayleigh <- K * conc_g_ml / (1 / true_mw + 2 * a2 * conc_g_ml)

  df <- tibble::tibble(sample_id = "s1")
  df$conc <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, conc_g_ml * 1000)
  ))
  df$ls90 <- measure::new_measure_list(list(
    measure::new_measure_tbl(elution, rayleigh)
  ))

  run_a2 <- function(a2_val) {
    recipes::recipe(~., data = df) |>
      step_sec_mals(
        mals_col = "ls90",
        concentration_col = "conc",
        concentration_unit = "mg/mL",
        dn_dc = dn_dc,
        wavelength = 658,
        solvent_ri = n0,
        angles = 90,
        second_virial = a2_val,
        calibration_constant = 1.0,
        output_mw = "mw_mals"
      ) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  }

  out_a2 <- run_a2(a2)
  out_no_a2 <- run_a2(0)
  mid <- which.min(abs(elution - 9.0))
  expect_equal(out_a2$mw_mals[[1]]$value[mid], true_mw, tolerance = 0.01)
  expect_lt(out_no_a2$mw_mals[[1]]$value[mid], 0.8 * true_mw)

  # Constant-MW monodisperse slices -> NA conformation slope without error
  df_const <- tibble::tibble(
    sample_id = "mono",
    mw_mals = measure::new_measure_list(list(
      measure::new_measure_tbl(elution, rep(5e4, length(elution)))
    )),
    rg_mals = measure::new_measure_list(list(
      measure::new_measure_tbl(elution, rep(20, length(elution)))
    ))
  )
  conf_const <- measure_sec_conformation(df_const)
  expect_true(is.na(conf_const$slope[1]))
  expect_true(is.na(conf_const$regime[1]))

  # Misaligned Rg grid is rejected explicitly
  df_misaligned <- tibble::tibble(
    sample_id = "bad",
    mw_mals = measure::new_measure_list(list(
      measure::new_measure_tbl(elution, rep(5e4, length(elution)))
    )),
    rg_mals = measure::new_measure_list(list(
      measure::new_measure_tbl(elution + 0.1, rep(20, length(elution)))
    ))
  )
  expect_error(measure_sec_conformation(df_misaligned))
})

test_that("MALS and conjugate fits respect detector identities across permutations", {
  x <- seq(5, 15, by = 0.05)
  y <- exp(-0.5 * ((x - 10) / 0.5)^2)
  curve <- function(v) {
    measure::new_measure_list(list(measure::new_measure_tbl(x, v)))
  }
  d <- tibble::tibble(
    conc = curve(y),
    ri = curve(0.00016 * y),
    uv = curve(0.7 * y),
    a = curve(1.1e-5 * y),
    b = curve(1e-5 * y),
    c = curve(0.9e-5 * y)
  )
  cols <- c("a", "b", "c")
  angles <- c(45, 90, 135)
  expect_error(measure_sec_mals_normalize(d, rep("a", 3), angles), "unique")
  norm <- measure_sec_mals_normalize(d, cols, angles, window = c(7, 13))
  for (conjugate in c(FALSE, TRUE)) {
    mass <- function(
      ch = cols,
      theta = angles,
      factors = norm,
      cal = c(a = 1.05, b = 1, c = 0.95)
    ) {
      rec <- recipes::recipe(~., data = d)
      if (conjugate) {
        rec <- step_sec_conjugate(
          rec,
          mals_col = ch,
          angles = theta,
          dn_dc_a = 0.185,
          dn_dc_b = 0.135,
          ext_a = 1400,
          ext_b = 0,
          calibration_constant = cal,
          normalization_factors = factors,
          output_mw = "mw"
        )
      } else {
        rec <- step_sec_mals(
          rec,
          mals_col = ch,
          angles = theta,
          concentration_col = "conc",
          concentration_unit = "mg/mL",
          dn_dc = 0.185,
          calibration_constant = cal,
          normalization_factors = factors,
          output_mw = "mw"
        )
      }
      recipes::bake(recipes::prep(rec), new_data = NULL)$mw[[1]]$value[101]
    }
    target <- mass()
    expect_true(is.finite(target))
    expect_equal(mass(rev(cols), rev(angles)), target)
    expect_equal(mass(rev(cols), norm$angles), target)
    expect_equal(mass(factors = unname(norm$factors)), target)
    expect_error(mass(rep("a", 3)), "unique")
    expect_error(mass(theta = rev(angles)), "angles")
    bad <- norm
    names(bad$factors)[1] <- "typo"
    expect_error(mass(factors = bad), "detector")
    expect_error(mass(cal = c(a = 1, b = 1, 1)), "detector")
    expect_error(mass(factors = c(a = 1, b = 1, b = 1)), "detector")
  }
})

test_that("measure_sec_conformation reads log10 molecular weights", {
  mw <- 10^seq(5, 6, length.out = 50)
  curve <- function(value) {
    measure::new_measure_list(list(
      measure::new_measure_tbl(
        location = seq(15, 12, length.out = 50),
        value = value
      )
    ))
  }
  data <- tibble::tibble(sample_id = "a")
  data$rg <- curve(0.02 * mw^0.58)
  data$mw <- .sec_tag_mw_curve(curve(log10(mw)), "ri", "log10")

  result <- measure_sec_conformation(data, mw_col = "mw", rg_col = "rg")
  expect_equal(result$slope, 0.58)
  expect_identical(result$regime, "random_coil")
})
