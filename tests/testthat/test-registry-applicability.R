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
})
