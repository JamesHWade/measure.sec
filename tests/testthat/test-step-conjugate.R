test_that("step_sec_conjugate recovers exact protein and PEG molar masses for a PEGylated protein", {
  # Simulate a PEGylated protein (e.g. 50 kDa protein + 20 kDa PEG = 70 kDa total)
  # Protein (A): dn/dc = 0.185 mL/g, ext = 1400 mL/(g*cm) (i.e. 1.4 mL/(mg*cm))
  # PEG (B):     dn/dc = 0.135 mL/g, ext = 0 mL/(g*cm) (UV-transparent at 280 nm!)
  elution <- seq(6, 12, by = 0.05)
  angles <- c(45, 90, 135)
  mals_cols <- paste0("ls_", angles)

  # Compositional drift across elution: heavier front has slightly higher PEG fraction
  true_mw_a <- rep(50000, length(elution))
  true_mw_b <- 20000 + 8000 * (9.0 - elution)
  true_mw_tot <- true_mw_a + true_mw_b
  true_w_a <- true_mw_a / true_mw_tot
  true_rg_cm <- (0.015 * true_mw_tot^0.55) * 1e-7

  c_tot <- 0.001 * exp(-0.5 * ((elution - 9.0) / 0.4)^2) # g/mL
  c_a <- c_tot * true_w_a
  c_b <- c_tot * (1 - true_w_a)

  dn_dc_a <- 0.185
  dn_dc_b <- 0.135
  ext_a <- 1400
  ext_b <- 0

  dn_sig <- dn_dc_a * c_a + dn_dc_b * c_b
  uv_sig <- ext_a * c_a + ext_b * c_b
  dn_dc_eff <- true_w_a * dn_dc_a + (1 - true_w_a) * dn_dc_b

  n0 <- 1.333
  wl_nm <- 658
  wl_cm <- wl_nm * 1e-7
  K_eff <- 4 * pi^2 * n0^2 * dn_dc_eff^2 / (6.02214076e23 * wl_cm^4)

  debye_P <- function(rg_cm, angle_deg) {
    q <- 4 * pi * n0 / wl_cm * sin(angle_deg * pi / 360)
    x <- (q * rg_cm)^2
    ifelse(x < 1e-3, 1 - x / 3 + x^2 / 12, 2 * (exp(-x) - 1 + x) / x^2)
  }

  df <- tibble::tibble(sample_id = "peg_protein")
  df$ri <- measure::new_measure_list(list(measure::new_measure_tbl(
    elution,
    dn_sig
  )))
  df$uv <- measure::new_measure_list(list(measure::new_measure_tbl(
    elution,
    uv_sig
  )))
  for (j in seq_along(angles)) {
    r_sig <- K_eff * c_tot * true_mw_tot * debye_P(true_rg_cm, angles[j])
    df[[mals_cols[j]]] <- measure::new_measure_list(list(
      measure::new_measure_tbl(elution, r_sig)
    ))
  }

  out <- recipes::recipe(~., data = df) |>
    step_sec_conjugate(
      uv_col = "uv",
      ri_col = "ri",
      mals_col = mals_cols,
      dn_dc_a = dn_dc_a,
      dn_dc_b = dn_dc_b,
      ext_a = ext_a,
      ext_b = ext_b,
      angles = angles,
      formalism = "berry",
      wavelength = wl_nm,
      solvent_ri = n0,
      calibration_constant = 1.0,
      output_rg = "rg_conj"
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  core <- abs(elution - 9.0) <= 0.6
  expect_equal(
    out$fraction_a[[1]]$value[core],
    true_w_a[core],
    tolerance = 1e-6
  )
  expect_equal(
    out$mw_total[[1]]$value[core],
    true_mw_tot[core],
    tolerance = 0.01
  )
  expect_equal(out$mw_a[[1]]$value[core], true_mw_a[core], tolerance = 0.01)
  expect_equal(out$mw_b[[1]]$value[core], true_mw_b[core], tolerance = 0.01)

  summ <- out$.conjugate_summary[[1]]
  expect_equal(summ$mw_a, 50000, tolerance = 0.01)
  expect_equal(summ$mw_b, 20000, tolerance = 0.02)
  expect_equal(summ$mw_total, 70000, tolerance = 0.01)
})

test_that("step_sec_conjugate rejects singular UV/RI response matrices", {
  df <- tibble::tibble(sample_id = "bad")
  expect_error(
    step_sec_conjugate(
      recipes::recipe(~., data = df),
      dn_dc_a = 0.18,
      dn_dc_b = 0.09,
      ext_a = 1000,
      ext_b = 500
    ),
    "singular"
  )
})

test_that("step_sec_conjugate converts time axes to volume and respects integration window and exclusions", {
  # Time axis in minutes at 0.5 mL/min with two distinct peaks:
  # Peak 1 (t = 8 min): 100% component A, Mw = 50 kDa
  # Peak 2 (t = 14 min): 100% component B, Mw = 200 kDa
  time_min <- seq(4, 18, by = 0.05)
  flow_ml_min <- 0.5
  c_a <- 0.001 * exp(-0.5 * ((time_min - 8.0) / 0.35)^2)
  c_b <- 0.001 * exp(-0.5 * ((time_min - 14.0) / 0.35)^2)

  dn_dc_a <- 0.185
  dn_dc_b <- 0.135
  ext_a <- 1200
  ext_b <- 10
  n0 <- 1.333
  wl_cm <- 658e-7
  k_const <- function(dn) 4 * pi^2 * n0^2 * dn^2 / (6.02214076e23 * wl_cm^4)

  ri_sig <- dn_dc_a * c_a + dn_dc_b * c_b
  uv_sig <- ext_a * c_a + ext_b * c_b
  ls_sig <- k_const(dn_dc_a) * c_a * 50000 + k_const(dn_dc_b) * c_b * 200000

  df <- tibble::tibble(
    sample_id = "two_peak",
    uv = measure::new_measure_list(list(
      measure::new_measure_tbl(time_min, uv_sig)
    )),
    ri = measure::new_measure_list(list(
      measure::new_measure_tbl(time_min, ri_sig)
    )),
    mals = measure::new_measure_list(list(
      measure::new_measure_tbl(time_min, ls_sig)
    ))
  )

  # Window selecting only Peak 1 (t in [6.5, 9.5] min)
  out_win <- recipes::recipe(~., data = df) |>
    step_sec_integration_window(start = 6.5, end = 9.5) |>
    step_sec_conjugate(
      uv_col = "uv",
      ri_col = "ri",
      mals_col = "mals",
      dn_dc_a = dn_dc_a,
      dn_dc_b = dn_dc_b,
      ext_a = ext_a,
      ext_b = ext_b,
      wavelength = 658,
      solvent_ri = n0,
      calibration_constant = 1.0,
      elution_units = "min",
      flow_rate = flow_ml_min
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  sm <- out_win$.conjugate_summary[[1]]
  expect_equal(sm$mw_total, 50000, tolerance = 0.02)
  expect_gt(sm$weight_fraction_a, 0.98)
  # Exact mass of Peak 1 in mg: integral(c_a dt) * flow_rate * 1000
  expected_mass_mg <- 0.001 * 0.35 * sqrt(2 * pi) * flow_ml_min * 1000
  expect_equal(sm$total_mass_mg, expected_mass_mg, tolerance = 0.02)

  # Excluding Peak 2 via step_sec_exclude_regions yields the same Peak 1 summary
  out_excl <- recipes::recipe(~., data = df) |>
    step_sec_exclude_regions(
      regions = data.frame(start = 12.0, end = 16.5),
      purpose = "integration"
    ) |>
    step_sec_conjugate(
      uv_col = "uv",
      ri_col = "ri",
      mals_col = "mals",
      dn_dc_a = dn_dc_a,
      dn_dc_b = dn_dc_b,
      ext_a = ext_a,
      ext_b = ext_b,
      wavelength = 658,
      solvent_ri = n0,
      calibration_constant = 1.0,
      elution_units = "min",
      flow_rate = flow_ml_min
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  expect_equal(
    out_excl$.conjugate_summary[[1]]$mw_total,
    50000,
    tolerance = 0.02
  )
  expect_equal(
    out_excl$.conjugate_summary[[1]]$total_mass_mg,
    expected_mass_mg,
    tolerance = 0.02
  )

  # fit_order = 2 with only 2 angles is rejected upfront
  expect_error(
    step_sec_conjugate(
      recipes::recipe(~., data = df),
      mals_col = c("mals", "mals"),
      angles = c(45, 90),
      fit_order = 2L,
      dn_dc_a = dn_dc_a,
      dn_dc_b = dn_dc_b,
      ext_a = ext_a,
      ext_b = ext_b
    ),
    "at least 3"
  )

  # Clipped window through constant concentration integrates exact window width
  loc_flat <- 0:4
  c_flat <- rep(0.001, length(loc_flat))
  df_flat <- tibble::tibble(
    sample_id = "flat",
    uv = measure::new_measure_list(list(
      measure::new_measure_tbl(loc_flat, ext_a * c_flat)
    )),
    ri = measure::new_measure_list(list(
      measure::new_measure_tbl(loc_flat, dn_dc_a * c_flat)
    )),
    mals = measure::new_measure_list(list(
      measure::new_measure_tbl(loc_flat, k_const(dn_dc_a) * c_flat * 50000)
    ))
  )
  out_flat <- recipes::recipe(~., data = df_flat) |>
    step_sec_integration_window(start = 1, end = 3) |>
    step_sec_conjugate(
      uv_col = "uv",
      ri_col = "ri",
      mals_col = "mals",
      dn_dc_a = dn_dc_a,
      dn_dc_b = dn_dc_b,
      ext_a = ext_a,
      ext_b = ext_b,
      wavelength = 658,
      solvent_ri = n0,
      calibration_constant = 1.0
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)
  # Window [1, 3] (width = 2 mL) at 1 mg/mL -> exact 2.0 mg (not 3.0 mg!)
  expect_equal(
    out_flat$.conjugate_summary[[1]]$total_mass_mg,
    2.0,
    tolerance = 1e-10
  )

  # Missing UV reading inside integration support must be rejected rather than zeroed
  uv_miss <- c_flat * ext_a
  uv_miss[3] <- NA_real_
  df_miss <- tibble::tibble(
    sample_id = "missing_uv",
    uv = measure::new_measure_list(list(
      measure::new_measure_tbl(loc_flat, uv_miss)
    )),
    ri = df_flat$ri,
    mals = df_flat$mals
  )
  expect_error(
    recipes::recipe(~., data = df_miss) |>
      step_sec_conjugate(
        uv_col = "uv",
        ri_col = "ri",
        mals_col = "mals",
        dn_dc_a = dn_dc_a,
        dn_dc_b = dn_dc_b,
        ext_a = ext_a,
        ext_b = ext_b,
        wavelength = 658,
        solvent_ri = n0,
        calibration_constant = 1.0
      ) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL),
    "missing or non-finite"
  )

  # Excluded detector artifacts must not inflate multi-angle noise estimates
  loc_art <- seq(0, 20, by = 0.1)
  c_art <- 0.001 * exp(-0.5 * ((loc_art - 8) / 0.5)^2)
  k_art <- k_const(dn_dc_a)
  r_base <- k_art * c_art * 80000
  r_spike <- r_base
  r_spike[loc_art >= 14 & loc_art <= 18] <- -0.05 # large excluded negative artifact
  df_art <- tibble::tibble(
    sample_id = "artifact",
    uv = measure::new_measure_list(list(
      measure::new_measure_tbl(loc_art, c_art * ext_a)
    )),
    ri = measure::new_measure_list(list(
      measure::new_measure_tbl(loc_art, c_art * dn_dc_a)
    )),
    ls45 = measure::new_measure_list(list(
      measure::new_measure_tbl(loc_art, r_spike)
    )),
    ls90 = measure::new_measure_list(list(
      measure::new_measure_tbl(loc_art, r_base)
    )),
    ls135 = measure::new_measure_list(list(
      measure::new_measure_tbl(loc_art, r_base * 0.99)
    ))
  )
  df_clean <- df_art
  df_clean$ls45 <- measure::new_measure_list(list(
    measure::new_measure_tbl(loc_art, r_base)
  ))
  run_art <- function(d) {
    recipes::recipe(~., data = d) |>
      step_sec_exclude_regions(
        regions = data.frame(start = 13.5, end = 18.5),
        purpose = "integration"
      ) |>
      step_sec_conjugate(
        uv_col = "uv",
        ri_col = "ri",
        mals_col = c("ls45", "ls90", "ls135"),
        angles = c(45, 90, 135),
        fit_order = 1L,
        dn_dc_a = dn_dc_a,
        dn_dc_b = dn_dc_b,
        ext_a = ext_a,
        ext_b = ext_b,
        wavelength = 658,
        solvent_ri = n0,
        calibration_constant = 1.0
      ) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  }
  expect_equal(
    run_art(df_art)$.conjugate_summary[[1]]$mw_total,
    run_art(df_clean)$.conjugate_summary[[1]]$mw_total,
    tolerance = 1e-10
  )
})
