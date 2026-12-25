test_that("known polymers are recovered without noise", {
  cases <- list(
    list(mw = 3e4, dispersity = 1.05),
    list(mw = 1e5, dispersity = 2),
    list(mw = 5e5, dispersity = 2),
    list(mw = 2e6, dispersity = 1.5),
    list(mw = c(3e4, 1e6), dispersity = c(1.1, 1.1), fraction = c(0.6, 0.4))
  )
  runs <- lapply(cases, function(x) do.call(td_run, x))
  baked <- td_bake(td_data(runs))
  for (i in seq_along(runs)) {
    truth <- attr(runs[[i]], "truth")
    error <- td_error(baked, truth, i)
    expect_lt(abs(error[["mn"]]), 0.01)
    expect_lt(abs(error[["mw"]]), 0.01)
    expect_lt(abs(error[["mz"]]), 0.03)
    result <- baked$.triple_detection[[i]]
    expect_equal(result$mw_area, truth[["mw"]], tolerance = 0.01)
    expect_equal(result$iv_area, truth[["iv"]], tolerance = 0.01)
  }
})

test_that("viscosity corrects 90 degree scattering of large coils", {
  run <- td_run(5e5, 2)
  truth <- attr(run, "truth")
  rals <- c(rals = "rals")
  corrected <- td_bake(td_data(list(run)), scattering_cols = rals)
  plain <- suppressWarnings(
    recipes::recipe(~., data = td_data(list(run))) |>
      step_sec_ri(measures = "ri", dn_dc = 0.185) |>
      step_sec_integration_window(measures = "ri") |>
      step_sec_rals(
        measures = "rals",
        concentration_col = "ri",
        dn_dc = 0.185,
        solvent_ri = 1.405,
        calibration_constant = 1,
        output_mw = "mw_triple"
      ) |>
      step_sec_mw_averages(measures = "ri", mw_col = "mw_triple") |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  )
  expect_lt(td_error(plain, truth)[["mw"]], -0.1)
  expect_lt(abs(td_error(corrected, truth)[["mw"]]), 0.03)
  expect_lt(corrected$.triple_detection[[1]]$form_factor_min, 0.7)

  # Coil sizes agree with the independent size law within 5%.
  mw <- corrected$mw_triple[[1]]$value
  rg <- corrected$rg[[1]]$value
  middle <- which(mw > 1e5 & mw < 1e6)
  expect_lt(max(abs(rg[middle] / (td_rg(mw[middle]) * 1e7) - 1)), 0.05)
  expect_true(all(corrected$rh[[1]]$value[middle] < rg[middle]))
})

test_that("the virial term is removed", {
  run <- td_run(2e5, 1.5, mass = 1e-3, second_virial = 5e-4)
  truth <- attr(run, "truth")
  data <- td_data(list(run))
  expect_lt(td_error(td_bake(data), truth)[["mw"]], -0.03)
  expect_lt(
    abs(td_error(td_bake(data, second_virial = 5e-4), truth)[["mw"]]),
    0.01
  )
})

test_that("noise does not reach the averages through weak slices", {
  set.seed(61)
  runs <- replicate(25, td_run(1e5, 2, noise = 0.005), simplify = FALSE)
  truth <- attr(runs[[1]], "truth")
  baked <- td_bake(td_data(runs))
  errors <- vapply(
    seq_along(runs),
    function(i) td_error(baked, truth, i),
    truth[1:3]
  )
  spread <- apply(abs(errors), 1, stats::quantile, 0.9)
  expect_lt(spread[["mn"]], 0.1)
  expect_lt(spread[["mw"]], 0.03)
  expect_lt(spread[["mz"]], 0.15)
})

test_that("single-angle steps feed the averages", {
  run <- td_run(5e4, 1.8)
  truth <- attr(run, "truth")
  data <- td_data(list(run))
  start <- recipes::recipe(~., data = data) |>
    step_sec_ri(measures = "ri", dn_dc = 0.185) |>
    step_sec_integration_window(measures = "ri")
  finish <- function(recipe) {
    suppressWarnings(
      recipe |>
        step_sec_mw_averages(measures = "ri", mw_col = "m") |>
        recipes::prep() |>
        recipes::bake(new_data = NULL)
    )
  }
  lals <- finish(step_sec_lals(
    start,
    measures = "lals",
    concentration_col = "ri",
    dn_dc = 0.185,
    solvent_ri = 1.405,
    calibration_constant = 1,
    output_mw = "m"
  ))
  expect_lt(max(abs(td_error(lals, truth))), 0.03)
  mals <- finish(step_sec_mals(
    start,
    mals_col = "lals",
    concentration_col = "ri",
    dn_dc = 0.185,
    solvent_ri = 1.405,
    wavelength = 670,
    angles = 7,
    calibration_constant = 1,
    output_mw = "m"
  ))
  expect_equal(mals$mw_mw, lals$mw_mw, tolerance = 1e-6)

  none <- step_sec_lals(
    start,
    measures = "lals",
    concentration_col = "ri",
    dn_dc = 0.185,
    calibration_constant = 1,
    output_mw = "m",
    tails = "none"
  )
  expect_error(finish(none), "tails")
})

test_that("weak scattering is reported", {
  set.seed(62)
  run <- td_run(2e4, 3, noise = 0.02)
  expect_warning(
    td_recipe(td_data(list(run))) |> recipes::prep() |> suppressMessages(),
    class = "measure_sec_extrapolated_tails"
  ) |>
    suppressWarnings()
  run$rals <- run$lals <- stats::rnorm(length(run$rals))
  expect_warning(
    recipes::recipe(~., data = td_data(list(run))) |>
      step_sec_ri(measures = "ri", dn_dc = 0.185) |>
      step_sec_triple_detection(
        visc_col = "sp",
        dn_dc = 0.185,
        calibration_constants = c(rals = 1e-9)
      ) |>
      recipes::prep(),
    class = "measure_sec_no_scattering"
  ) |>
    suppressWarnings()
})

test_that("a narrow standard gives back the instrument it was run on", {
  constants <- c(ri = 3.1e-3, rals = 2.2e-5, lals = 4e-5, viscometer = 1.3)
  instrument <- function(run) {
    truth <- attr(run, "truth")
    run <- Map(`/`, run, constants)
    names(run) <- c("ri", "rals", "lals", "sp")
    attr(run, "truth") <- truth
    run
  }
  measure_on <- function(...) {
    instrument(td_run(
      ...,
      delay = c(ls = -0.1, visc = 0.2),
      sigma = c(ri = 0.05, ls = 0.03, visc = 0.07)
    ))
  }
  standard <- measure_on(9e4, 1.03)
  calibrate <- function(...) {
    measure_sec_detector_calibration(
      td_data(list(standard)),
      scattering_cols = c(rals = "rals", lals = "lals"),
      visc_col = "sp",
      injection_mass = 0.2,
      mw = 9e4,
      intrinsic_visc = attr(standard, "truth")[["iv"]],
      dn_dc = 0.185,
      dispersity = 1.03,
      ...
    )
  }
  found <- calibrate(log_mw_slope = 0.55)
  expect_equal(found$constants, constants, tolerance = 0.01)
  expect_equal(
    unname(found$delay_volumes),
    c(-0.1, -0.1, 0.2),
    tolerance = 0.02
  )
  expect_equal(
    unname(found$broadening),
    c(-0.04, -0.04, sqrt(0.07^2 - 0.05^2)),
    tolerance = 0.05
  )
  # Dispersity moves the scattering peak, which must not pass for a delay.
  expect_warning(biased <- calibrate(), "log_mw_slope")
  expect_lt(biased$delay_volumes[["rals"]], -0.115)

  # Constants, delays and broadening carry over to a broad unknown.
  unknown <- measure_on(3e5, 2.5)
  baked <- td_bake(
    td_data(list(unknown)),
    constants = found$constants,
    prepare = function(recipe) {
      recipe |>
        step_sec_detector_delay(
          reference = "ri",
          targets = names(found$delay_volumes),
          delay_volumes = found$delay_volumes,
          elution_units = "mL",
          method = "interpolate"
        ) |>
        step_sec_detector_broadening(broadening = found$broadening)
    }
  )
  error <- td_error(baked, attr(unknown, "truth"))
  expect_lt(max(abs(error[c("mn", "mw")])), 0.03)
  expect_equal(
    baked$.triple_detection[[1]]$iv_area,
    attr(unknown, "truth")[["iv"]],
    tolerance = 0.02
  )
  expect_output(print(found), "9e\\+04|90,000")
  expect_equal(nrow(tidy(found)), 3)
})

test_that("broadening is matched to the widest detector and keeps areas", {
  run <- td_run(1e5, 1.02, sigma = c(ri = 0.05, ls = 0.03, visc = 0.07))
  baked <- recipes::recipe(~., data = td_data(list(run))) |>
    step_sec_detector_broadening(
      broadening = c(rals = -0.04, lals = -0.04, sp = sqrt(0.07^2 - 0.05^2))
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)
  width <- function(value) {
    centre <- sum(td_volume * value) / sum(value)
    sqrt(sum((td_volume - centre)^2 * value) / sum(value))
  }
  widths <- vapply(
    c("ri", "rals", "lals", "sp"),
    function(x) {
      width(baked[[x]][[1]]$value)
    },
    0
  )
  expect_lt(diff(range(widths)) / mean(widths), 0.01)
  expect_equal(baked$sp[[1]]$value, run$sp)
  expect_equal(sum(baked$rals[[1]]$value), sum(run$rals), tolerance = 1e-6)
  expect_error(
    step_sec_detector_broadening(
      recipes::recipe(~., data = td_data(list(run))),
      broadening = c(ri = 0.1)
    ),
    "reference"
  )
})

test_that("excluded solvent peaks do not affect the result", {
  run <- td_run(1e5, 1.5)
  truth <- attr(run, "truth")
  solvent <- exp(-0.5 * ((td_volume - 18.5) / 0.1)^2)
  run$ri <- run$ri - 3 * max(run$ri) * solvent
  run$rals <- run$rals + 3 * max(run$rals) * solvent
  baked <- td_bake(
    td_data(list(run)),
    prepare = function(recipe) {
      step_sec_exclude_regions(
        recipe,
        measures = "ri",
        regions = tibble::tibble(start = 17.8, end = 19.2),
        purpose = "integration"
      )
    }
  )
  expect_lt(max(abs(td_error(baked, truth))), 0.03)
})

test_that("inputs are checked", {
  data <- td_data(list(td_run(1e5, 1.5)))
  recipe <- recipes::recipe(~., data = data)
  add <- function(...) {
    args <- utils::modifyList(
      list(
        recipe = recipe,
        visc_col = "sp",
        dn_dc = 0.185,
        calibration_constants = c(rals = 1)
      ),
      list(...)
    )
    do.call(step_sec_triple_detection, args)
  }
  expect_error(
    add(calibration_constants = c(lals = 1)),
    "calibration_constants"
  )
  expect_error(add(scattering_cols = "rals"), "named")
  expect_error(add(mh_a = 1.2), "flexible")
  expect_error(add(dn_dc_column = "x"), "either")
  expect_error(
    recipes::prep(add(visc_col = "nope", concentration_unit = "g/mL")),
    "nope"
  )
  step <- add(concentration_unit = "g/mL")
  expect_output(print(step$steps[[1]]), "rals 90 deg")
  expect_equal(tidy(step$steps[[1]])$angle, 90)
})

test_that("viscosity plots name a unit only when it is known", {
  column <- measure::new_measure_list(list())
  expect_no_match(
    paste(deparse(.sec_viscosity_label(column)[[1]]), collapse = ""),
    "/g"
  )
  attr(column, "sec_intrinsic_viscosity_unit") <- "dL/g"
  expect_match(
    paste(deparse(.sec_viscosity_label(column)), collapse = ""),
    "dL/g"
  )
})

test_that("a failed viscometer gives no uncorrected molecular weight", {
  set.seed(63)
  good <- td_run(5e5, 2, noise = 0.001)
  flat <- noisy <- good
  flat$sp <- rep(0, length(flat$sp))
  noisy$sp <- stats::rnorm(length(noisy$sp), sd = 0.01)
  recipe <- recipes::recipe(~., data = td_data(list(good, flat, noisy))) |>
    step_sec_ri(measures = "ri", dn_dc = 0.185) |>
    step_sec_integration_window(measures = "ri") |>
    step_sec_triple_detection(
      visc_col = "sp",
      dn_dc = 0.185,
      calibration_constants = c(rals = 1)
    )
  expect_warning(
    prepped <- recipes::prep(recipe),
    class = "measure_sec_no_viscosity"
  )
  baked <- suppressWarnings(recipes::bake(prepped, new_data = NULL))
  expect_true(any(is.finite(baked$mw_triple[[1]]$value)))
  expect_true(all(is.na(baked$mw_triple[[2]]$value)))
  expect_true(all(is.na(baked$mw_triple[[3]]$value)))
  expect_true(is.na(baked$.triple_detection[[2]]$mw_area))
})

test_that("slices without a reading stay missing", {
  run <- td_run(1e5, 1.5)
  data <- td_data(list(run))
  gone <- td_volume > 14.2
  data$lals[[1]]$value[gone] <- NA
  baked <- suppressWarnings(
    recipes::recipe(~., data = data) |>
      step_sec_ri(measures = "ri", dn_dc = 0.185) |>
      step_sec_integration_window(measures = "ri") |>
      step_sec_lals(
        measures = "lals",
        concentration_col = "ri",
        dn_dc = 0.185,
        solvent_ri = 1.405,
        calibration_constant = 1
      ) |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  )
  mw <- baked$mw_lals[[1]]$value
  expect_true(all(is.na(mw[gone])))
  expect_true(any(is.finite(mw[!gone])))
})

test_that("area results do not depend on how tails are shown", {
  set.seed(64)
  data <- td_data(list(td_run(1e5, 2, noise = 0.01)))
  bake <- function(tails) {
    suppressWarnings(
      recipes::recipe(~., data = data) |>
        step_sec_ri(measures = "ri", dn_dc = 0.185) |>
        step_sec_integration_window(measures = "ri") |>
        step_sec_triple_detection(
          visc_col = "sp",
          dn_dc = 0.185,
          calibration_constants = c(rals = 1),
          tails = tails
        ) |>
        recipes::prep() |>
        recipes::bake(new_data = NULL)
    )
  }
  fit <- bake("fit")
  none <- bake("none")
  expect_equal(none$.triple_detection, fit$.triple_detection)
  expect_gt(
    sum(is.na(none$mw_triple[[1]]$value)),
    sum(is.na(fit$mw_triple[[1]]$value))
  )
})

test_that("the default viscometer step can feed calibration and detection", {
  run <- td_run(9e4, 1.03, noise = 0.001, delay = c(ls = -0.1, visc = 0.2))
  truth <- attr(run, "truth")
  run$ip <- rep(5000, length(td_volume))
  run$dp <- run$sp * run$ip / (4 + 2 * run$sp)
  start <- recipes::recipe(~., data = td_data(list(run))) |>
    step_sec_viscometer(dp_col = "dp", ip_col = "ip")
  baked <- recipes::prep(start) |> recipes::bake(new_data = NULL)
  expect_true(anyNA(baked$specific_visc[[1]]$value))
  found <- measure_sec_detector_calibration(
    baked,
    visc_col = "specific_visc",
    injection_mass = 0.2,
    mw = 9e4,
    intrinsic_visc = truth[["iv"]],
    dn_dc = 0.185,
    dispersity = 1.03,
    log_mw_slope = 0.55
  )
  expect_equal(found$constants[["viscometer"]], 1, tolerance = 0.02)
  expect_equal(found$delay_volumes[["specific_visc"]], 0.2, tolerance = 0.03)

  result <- suppressWarnings(
    start |>
      step_sec_detector_delay(
        reference = "ri",
        targets = names(found$delay_volumes),
        delay_volumes = found$delay_volumes,
        elution_units = "mL",
        method = "interpolate"
      ) |>
      step_sec_ri(
        measures = "ri",
        dn_dc = 0.185,
        instrument_constant = found$constants[["ri"]]
      ) |>
      step_sec_integration_window(measures = "ri") |>
      step_sec_triple_detection(
        dn_dc = 0.185,
        calibration_constants = found$constants
      ) |>
      step_sec_mw_averages(measures = "ri", mw_col = "mw_triple") |>
      recipes::prep() |>
      recipes::bake(new_data = NULL)
  )
  expect_lt(abs(td_error(result, truth)[["mw"]]), 0.02)
  expect_equal(
    result$.triple_detection[[1]]$iv_area,
    truth[["iv"]],
    tolerance = 0.02
  )

  middle <- which.max(baked$specific_visc[[1]]$value)
  baked$specific_visc[[1]]$value[middle] <- NA
  expect_error(
    measure_sec_detector_calibration(
      baked,
      visc_col = "specific_visc",
      injection_mass = 0.2,
      mw = 9e4,
      intrinsic_visc = 0.41,
      dn_dc = 0.185
    ),
    "missing readings"
  )
})

test_that("angles that disagree are reported", {
  set.seed(65)
  runs <- list(td_run(5e5, 2, noise = 0.002), td_run(3e4, 1.1, noise = 0.005))
  data <- td_data(runs)
  bake <- function(constants) {
    recipes::recipe(~., data = data) |>
      step_sec_ri(measures = "ri", dn_dc = 0.185) |>
      step_sec_integration_window(measures = "ri") |>
      step_sec_triple_detection(
        scattering_cols = c(rals = "rals", lals = "lals"),
        visc_col = "sp",
        dn_dc = 0.185,
        calibration_constants = constants
      ) |>
      recipes::prep()
  }
  expect_no_warning(
    right <- bake(c(rals = 1, lals = 1)),
    class = "measure_sec_angle_disagreement"
  )
  right <- recipes::bake(right, new_data = NULL)
  for (i in 1:2) {
    by_angle <- right$.triple_detection[[i]]$mw_by_angle[[1]]
    expect_named(by_angle, c("rals", "lals"))
    expect_lt(max(by_angle) / min(by_angle) - 1, 0.05)
  }
  expect_warning(
    bake(c(rals = 1.2, lals = 1)),
    class = "measure_sec_angle_disagreement"
  )
  data$lals <- measure::new_measure_list(lapply(data$lals, function(x) {
    x$value <- 0 * x$value
    x
  }))
  suppressWarnings(
    expect_warning(
      bake(c(rals = 1, lals = 1)),
      "no usable signal",
      class = "measure_sec_angle_disagreement"
    ),
    classes = "measure_sec_extrapolated_mass"
  )
})

test_that("pressures in different units are reported", {
  at <- seq(8, 12, by = 0.01)
  dp <- 0.4 * exp(-(at - 10)^2 / 0.1)
  data <- tibble::tibble(sample_id = "a")
  data$dp <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = at, value = dp)
  ))
  data$dp_pa <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = at, value = dp * 1000)
  ))
  data$ip <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = at, value = rep(33, length(at)))
  ))
  prep <- function(dp_col) {
    recipes::recipe(~., data = data) |>
      step_sec_viscometer(dp_col = dp_col, ip_col = "ip") |>
      recipes::prep()
  }
  expect_no_warning(prep("dp"), class = "measure_sec_pressure_units")
  expect_warning(prep("dp_pa"), class = "measure_sec_pressure_units")
})
