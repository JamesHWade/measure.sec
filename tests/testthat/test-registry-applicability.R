test_that("measure.sec registers applicability metadata when measure supports it", {
  skip_if_not(
    "include_applicability" %in% names(formals(measure::measure_steps)),
    "Installed measure does not yet support step applicability metadata"
  )

  sec_steps <- measure::measure_steps(
    packs = "measure.sec",
    include_applicability = TRUE
  )
  expect_gt(nrow(sec_steps), 0L)
  has_app <- vapply(
    sec_steps$applicability,
    inherits,
    logical(1),
    "measure_step_applicability"
  )
  expect_true(all(has_app))

  # Single-channel 1D measure_list: mw_averages applies, detector_delay requires 2 channels
  single_ch <- tibble::tibble(
    id = "s1",
    .measures = measure::new_measure_list(list(
      measure::new_measure_tbl(1:10, stats::dnorm(1:10, 5, 1))
    ))
  )
  eval_single <- measure::measure_applicable_steps(
    single_ch,
    packs = "measure.sec"
  )
  expect_identical(
    eval_single$status[eval_single$step_name == "step_sec_mw_averages"],
    "applicable"
  )
  expect_identical(
    eval_single$status[eval_single$step_name == "step_sec_detector_delay"],
    "not_applicable"
  )
  expect_identical(
    eval_single$deciding_declaration[
      eval_single$step_name == "step_sec_detector_delay"
    ],
    "input_structure.min_channels"
  )

  # PR #107 review fixes: .peaks col, no calibration role req, 2-ch MALS/LALS/RALS/IV,
  # step-specific effects, and accurate per-step min_points
  app_of <- function(nm) {
    sec_steps$applicability[[match(nm, sec_steps$step_name)]]
  }
  expect_identical(
    app_of("step_sec_peaks_refine")$required_context$required_columns,
    ".peaks"
  )
  expect_identical(
    app_of("step_sec_peaks_deconvolve")$required_context$required_columns,
    ".peaks"
  )
  expect_identical(
    app_of("step_sec_conventional_cal")$required_context$required_roles,
    character()
  )
  expect_identical(
    app_of("step_sec_universal_cal")$required_context$required_roles,
    character()
  )
  expect_identical(
    eval_single$status[eval_single$step_name == "step_sec_conventional_cal"],
    "applicable"
  )
  expect_identical(
    eval_single$status[eval_single$step_name == "step_sec_universal_cal"],
    "applicable"
  )

  for (st in c(
    "step_sec_mals",
    "step_sec_lals",
    "step_sec_rals",
    "step_sec_intrinsic_visc"
  )) {
    expect_identical(app_of(st)$input_structure$min_channels, 2L, info = st)
    expect_identical(
      eval_single$status[eval_single$step_name == st],
      "not_applicable",
      info = st
    )
  }

  expect_identical(
    app_of("step_sec_concentration")$effect,
    "calculate_concentration"
  )
  expect_identical(
    app_of("step_sec_intrinsic_visc")$effect,
    "calculate_intrinsic_viscosity"
  )
  expect_identical(app_of("step_sec_mw_averages")$effect, "calculate_mw")

  expect_identical(
    app_of("step_sec_peaks_detect")$input_structure$min_points,
    10L
  )
  expect_identical(
    app_of("step_sec_band_broadening")$input_structure$min_points,
    10L
  )
  expect_identical(
    app_of("step_sec_concentration")$input_structure$min_points,
    2L
  )
  expect_identical(
    app_of("step_sec_mw_averages")$input_structure$min_points,
    2L
  )

  # Two-point input allows concentration/mw_averages but excludes peaks_detect/band_broadening
  two_pt <- tibble::tibble(
    id = "s1",
    .measures = measure::new_measure_list(list(
      measure::new_measure_tbl(c(1, 2), c(0.1, 0.2))
    ))
  )
  eval_two <- measure::measure_applicable_steps(two_pt, packs = "measure.sec")
  expect_identical(
    eval_two$status[eval_two$step_name == "step_sec_concentration"],
    "applicable"
  )
  expect_identical(
    eval_two$status[eval_two$step_name == "step_sec_mw_averages"],
    "applicable"
  )
  expect_identical(
    eval_two$status[eval_two$step_name == "step_sec_peaks_detect"],
    "not_applicable"
  )
  expect_identical(
    eval_two$status[eval_two$step_name == "step_sec_band_broadening"],
    "not_applicable"
  )
})

test_that("flow marker and broad standard declare what their input needs", {
  skip_if_not(
    "include_applicability" %in% names(formals(measure::measure_steps)),
    "Installed measure does not yet support step applicability metadata"
  )

  steps <- measure::measure_steps(
    packs = "measure.sec",
    include_applicability = TRUE
  )
  row_of <- function(step) steps[steps$step_name == step, ]
  marker <- row_of("step_sec_flow_marker")
  broad <- row_of("step_sec_broad_standard")

  expect_identical(marker$category, "alignment")
  expect_identical(marker$applicability[[1]]$effect, "align_axis")
  expect_identical(broad$category, "calibration")
  expect_identical(broad$applicability[[1]]$effect, "calibrate_axis")

  status_with <- function(points) {
    data <- tibble::tibble(id = "s1")
    data$ri <- measure::new_measure_list(list(
      measure::new_measure_tbl(seq_len(points), rep(1, points))
    ))
    result <- measure::measure_applicable_steps(data, packs = "measure.sec")
    rlang::set_names(result$status, result$step_name)
  }

  # A marker peak needs three readings. A calibration converts any number: the
  # minimum of ten readings applies to the standard, not to the sample.
  two <- status_with(2)
  expect_identical(two[["step_sec_flow_marker"]], "not_applicable")
  expect_identical(two[["step_sec_broad_standard"]], "applicable")
  expect_identical(status_with(3)[["step_sec_flow_marker"]], "applicable")
})

test_that("a broad standard calibrates a two-point sample as declared", {
  volume <- seq(10, 20, by = 0.1)
  sample <- tibble::tibble(id = "s1")
  sample$ri <- measure::new_measure_list(list(
    measure::new_measure_tbl(c(14, 15), c(1, 1))
  ))

  result <- recipes::recipe(~., data = sample) |>
    step_sec_broad_standard(
      broad_standard = data.frame(
        volume = volume,
        signal = dnorm(volume, mean = 15, sd = 1)
      ),
      known_mn = 50000,
      known_mw = 100000
    ) |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)

  expect_true(all(is.finite(result$mw[[1]]$value)))
})
