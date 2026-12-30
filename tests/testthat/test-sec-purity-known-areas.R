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
