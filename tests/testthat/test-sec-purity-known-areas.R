# Percentages from step_sec_aggregates(), step_sec_protein() and
# step_sec_oligomer(), checked against the areas used to build each trace.

purity_time <- seq(4, 16, by = 0.01)

purity_data <- function(areas, centers, sd = 0.2) {
  signal <- Reduce(
    `+`,
    Map(
      function(area, center) area * dnorm(purity_time, center, sd),
      areas,
      centers
    )
  )
  data <- tibble::tibble(sample_id = "a")
  data$uv <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = purity_time, value = signal)
  ))
  data
}

purity_bake <- function(recipe) {
  recipes::bake(recipes::prep(recipe), new_data = NULL)
}

test_that("aggregate percentages match the areas on each side", {
  data <- purity_data(c(2, 93, 5), c(7, 10, 13))
  recipe <- recipes::recipe(~., data = data)

  result <- recipe |>
    step_sec_aggregates(
      measures = "uv",
      monomer_start = 8.5,
      monomer_end = 11.5,
      method = "manual"
    ) |>
    purity_bake()
  expect_equal(
    c(result$purity_hmws, result$purity_monomer, result$purity_lmws),
    c(2, 93, 5),
    tolerance = 1e-3
  )

  result <- recipe |>
    step_sec_protein(
      monomer_start = 8.5,
      monomer_end = 11.5,
      include_oligomer = FALSE
    ) |>
    purity_bake()
  expect_equal(
    c(
      result$protein_hmws_pct,
      result$protein_monomer_pct,
      result$protein_lmws_pct
    ),
    c(2, 93, 5),
    tolerance = 1e-3
  )
})

test_that("automatic limits do not count the monomer's tails", {
  skip_if_not_installed("recipes")
  cases <- list(
    alone = list(areas = c(0, 100, 0), centers = c(7, 10, 13)),
    separate = list(areas = c(1.3, 98.5, 0.2), centers = c(8, 10, 13)),
    # A valley at 0.2% of the monomer height divides these.
    touching = list(areas = c(1, 98, 1), centers = c(9, 10, 11))
  )
  for (case in cases) {
    data <- purity_data(case$areas, case$centers)
    recipe <- recipes::recipe(~., data = data)
    aggregates <- recipe |>
      step_sec_aggregates(measures = "uv", hmws_threshold = 0) |>
      purity_bake()
    protein <- recipe |>
      step_sec_protein(include_oligomer = FALSE, aggregate_threshold = 0) |>
      purity_bake()
    for (result in list(
      c(
        aggregates$purity_hmws,
        aggregates$purity_monomer,
        aggregates$purity_lmws
      ),
      c(
        protein$protein_hmws_pct,
        protein$protein_monomer_pct,
        protein$protein_lmws_pct
      )
    )) {
      expect_lt(max(abs(result - case$areas)), 0.2)
    }
  }
})

test_that("a broader peak does not replace the tallest one", {
  # The broad peak has most of the area, and is 80% as tall or less.
  for (center in c(7, 13)) {
    for (height in c(0.8, 0.6, 0.4)) {
      signal <- dnorm(purity_time, 10, 0.1) /
        dnorm(0, 0, 0.1) +
        height * dnorm(purity_time, center, 0.6) / dnorm(0, 0, 0.6)
      data <- tibble::tibble(sample_id = "a")
      data$uv <- measure::new_measure_list(list(
        measure::new_measure_tbl(location = purity_time, value = signal)
      ))
      recipe <- recipes::recipe(~., data = data)
      monomer <- 100 * 0.1 / (0.1 + 0.6 * height)

      aggregates <- recipe |>
        step_sec_aggregates(measures = "uv") |>
        purity_bake()
      protein <- recipe |>
        step_sec_protein(include_oligomer = FALSE) |>
        purity_bake()
      expect_lt(abs(aggregates$purity_monomer - monomer), 0.3)
      expect_lt(abs(protein$protein_monomer_pct - monomer), 0.3)
    }
  }
})

test_that("a limit that is given is used when the other is automatic", {
  data <- purity_data(c(2, 93, 5), c(7, 10, 13))
  recipe <- recipes::recipe(~., data = data)
  result <- recipe |>
    step_sec_aggregates(measures = "uv", monomer_end = 14) |>
    purity_bake()
  expect_identical(result$purity_main_end, 14)
  expect_lt(abs(result$purity_monomer - 98), 0.1)

  result <- recipe |>
    step_sec_protein(monomer_start = 6, include_oligomer = FALSE) |>
    purity_bake()
  expect_identical(result$protein_main_start, 6)
  expect_lt(abs(result$protein_monomer_pct - 95), 0.1)
})

test_that("an aggregate without a valley gives a warning", {
  shoulder <- recipes::recipe(~., data = purity_data(c(2, 98), c(9.35, 10)))
  steps <- list(
    function(recipe, ...) step_sec_aggregates(recipe, measures = "uv", ...),
    function(recipe, ...) {
      step_sec_protein(recipe, include_oligomer = FALSE, ...)
    }
  )
  for (step in steps) {
    expect_warning(
      purity_bake(step(shoulder)),
      "unresolved species in row 1",
      class = "measure_sec_hidden_species"
    )
    # The shoulder is on the early side, so this limit settles it.
    expect_no_warning(purity_bake(step(shoulder, monomer_start = 9.5)))
  }

  # Neither an ordinary tail nor a separate peak is a hidden species.
  rate <- 1 / 0.4
  tail <- rate /
    2 *
    exp(rate / 2 * (20 + rate * 0.15^2 - 2 * purity_time)) *
    2 *
    pnorm((purity_time - 10 - rate * 0.15^2) / 0.15)
  data <- purity_data(c(1.3, 98.5, 0.2), c(8, 10, 13))
  tailing <- data
  tailing$uv <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = purity_time, value = tail)
  ))
  for (step in steps) {
    expect_no_warning(purity_bake(step(recipes::recipe(~., data = data))))
    expect_no_warning(purity_bake(step(recipes::recipe(~., data = tailing))))
  }
})

test_that("hmws_threshold treats weak early signal as baseline", {
  # Equal peak widths, so heights are in the same ratio as areas
  data <- purity_data(c(2, 98), c(7, 10))
  hmws <- function(threshold) {
    result <- recipes::recipe(~., data = data) |>
      step_sec_aggregates(
        measures = "uv",
        monomer_start = 8.5,
        monomer_end = 11.5,
        method = "manual",
        hmws_threshold = threshold
      ) |>
      purity_bake()
    c(result$purity_hmws, result$purity_monomer)
  }

  expect_equal(hmws(0), c(2, 98), tolerance = 1e-3)
  expect_equal(hmws(0.001), c(2, 98), tolerance = 0.02)
  expect_equal(hmws(0.03), c(0, 100), tolerance = 1e-3)
})

test_that("aggregate_threshold drops areas too small to report", {
  data <- purity_data(c(2, 93, 5), c(7, 10, 13))
  percentages <- function(threshold) {
    result <- recipes::recipe(~., data = data) |>
      step_sec_protein(
        monomer_start = 8.5,
        monomer_end = 11.5,
        aggregate_threshold = threshold,
        include_oligomer = FALSE
      ) |>
      purity_bake()
    c(
      result$protein_hmws_pct,
      result$protein_monomer_pct,
      result$protein_lmws_pct
    )
  }

  expect_equal(percentages(0), c(2, 93, 5), tolerance = 1e-3)
  expect_equal(
    percentages(0.03),
    c(0, 100 * 93 / 98, 100 * 5 / 98),
    tolerance = 1e-3
  )
  expect_equal(percentages(0.1), c(0, 100, 0), tolerance = 1e-3)
})

test_that("step_sec_protein does not report an unidentified dimer as zero", {
  data <- purity_data(c(3, 7, 90), c(7.6, 8.8, 10))
  prepared <- recipes::recipe(~., data = data) |>
    step_sec_protein(monomer_mw = 150000)

  expect_warning(
    prepped <- recipes::prep(prepared),
    class = "measure_sec_unidentified_oligomers"
  )
  result <- suppressWarnings(recipes::bake(prepped, new_data = data))
  expect_identical(result$protein_dimer_pct, NA_real_)
  expect_identical(result$protein_trimer_pct, NA_real_)
  expect_equal(result$protein_hmw_oligo_pct, 10, tolerance = 0.01)
  expect_equal(result$protein_monomer_oligo_pct, 90, tolerance = 0.01)
})

test_that("no early peaks means no dimer or trimer", {
  data <- purity_data(c(95, 5), c(10, 13))

  expect_no_warning(
    result <- recipes::recipe(~., data = data) |>
      step_sec_protein(monomer_mw = 150000) |>
      purity_bake()
  )
  expect_identical(result$protein_dimer_pct, 0)
  expect_identical(result$protein_trimer_pct, 0)
  expect_equal(result$protein_lmw_oligo_pct, 5, tolerance = 0.01)
})

test_that("step_sec_oligomer identifies a dimer only with molecular weights", {
  data <- purity_data(c(3, 7, 90), c(7.6, 8.8, 10))
  # 150 kDa at the monomer, 300 kDa at the dimer and 450 kDa at the trimer
  log_mw <- stats::approx(
    c(4, 7.6, 8.8, 10, 16),
    log10(c(3e6, 4.5e5, 3e5, 1.5e5, 1e4)),
    xout = purity_time
  )$y
  data$mw <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = purity_time, value = 10^log_mw)
  ))
  recipe <- recipes::recipe(~., data = data)

  with_mw <- recipe |>
    step_sec_oligomer(
      measures = "uv",
      monomer_mw = 150000,
      mw_column = "mw"
    ) |>
    purity_bake()
  expect_equal(
    c(with_mw$oligo_trimer_pct, with_mw$oligo_dimer_pct),
    c(3, 7),
    tolerance = 0.01
  )

  without_mw <- recipe |>
    step_sec_oligomer(measures = "uv", monomer_mw = 150000) |>
    purity_bake() |>
    suppressWarnings()
  expect_identical(without_mw$oligo_dimer_pct, NA_real_)
  expect_identical(without_mw$oligo_trimer_pct, NA_real_)
  expect_equal(without_mw$oligo_hmw_pct, 10, tolerance = 0.01)
})

test_that("step_sec_oligomer reads log10 molecular weights", {
  # The bundled sample holds 94% monomer, 3.5% dimer, 1.5% larger species and
  # 1% fragments
  run <- sec_protein[sec_protein$sample_id == "mAb-Stressed-1", ]
  standards <- data.frame(
    retention = c(12.4, 14.2, 16.0, 18.9),
    log_mw = log10(c(600000, 300000, 150000, 50000))
  )
  calibrated <- function(log_output) {
    recipes::recipe(uv_280_signal + elution_time ~ sample_id, data = run) |>
      recipes::update_role(sample_id, new_role = "id") |>
      measure::step_measure_input_long(
        uv_280_signal,
        location = dplyr::vars(elution_time),
        col_name = "uv"
      ) |>
      step_sec_baseline() |>
      step_sec_conventional_cal(
        standards = standards,
        fit_type = "linear",
        extrapolation = "linear",
        log_output = log_output
      )
  }
  species <- function(recipe, ...) {
    result <- recipe |>
      step_sec_oligomer(monomer_mw = 150000, mw_column = "mw", ...) |>
      purity_bake()
    result[startsWith(names(result), "oligo_")]
  }

  log10_scale <- species(calibrated(TRUE))
  expect_equal(
    unlist(log10_scale[paste0(
      "oligo_",
      c("monomer", "dimer", "hmw", "lmw"),
      "_pct"
    )]),
    c(94, 3.5, 1.5, 1),
    tolerance = 0.002,
    ignore_attr = TRUE
  )
  expect_equal(log10_scale$oligo_monomer_mw, 150000, tolerance = 0.01)
  expect_equal(log10_scale, species(calibrated(FALSE)))

  # The scale given by the user cannot contradict the recorded one
  expect_error(
    species(calibrated(TRUE), mw_scale = "absolute"),
    "conflicts with the recorded scale"
  )
})

test_that("step_sec_oligomer asks for the scale of values that are not g/mol", {
  data <- purity_data(c(10, 90), c(8, 10))
  log_mw <- stats::approx(
    c(4, 8, 10, 16),
    log10(c(3e6, 3e5, 1.5e5, 1e4)),
    xout = purity_time
  )$y
  data$mw <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = purity_time, value = log_mw)
  ))
  analyze <- function(...) {
    recipes::recipe(~., data = data) |>
      step_sec_oligomer(
        measures = "uv",
        monomer_mw = 150000,
        mw_column = "mw",
        ...
      ) |>
      purity_bake()
  }

  expect_error(analyze(), "too small to be in g/mol")
  result <- analyze(mw_scale = "log10")
  expect_equal(result$oligo_dimer_pct, 10, tolerance = 0.01)
  expect_equal(result$oligo_monomer_pct, 90, tolerance = 0.01)

  attr(data$mw, "sec_scattering_basis") <- "relative_uncalibrated"
  expect_error(analyze(mw_scale = "log10"), "uncalibrated scattering curve")
})

test_that("aggregate_threshold compares both sides with the original total", {
  # Dropping the 2% aggregate first would lift the fragment to 3.05%
  data <- purity_data(c(2, 95.01, 2.99), c(7, 10, 13))
  result <- recipes::recipe(~., data = data) |>
    step_sec_protein(
      monomer_start = 8.5,
      monomer_end = 11.5,
      aggregate_threshold = 0.03,
      include_oligomer = FALSE
    ) |>
    purity_bake()
  expect_equal(
    c(
      result$protein_hmws_pct,
      result$protein_monomer_pct,
      result$protein_lmws_pct
    ),
    c(0, 100, 0),
    tolerance = 1e-3
  )
})
