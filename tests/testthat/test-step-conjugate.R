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
