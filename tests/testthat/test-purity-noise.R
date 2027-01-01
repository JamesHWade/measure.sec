# Species percentages must not drift as detector noise rises.

noise_volume <- seq(6, 18, by = 0.02)
noise_peak <- function(area, center, volume = noise_volume) {
  area * dnorm(volume, center, 0.3)
}

noise_rows <- function(signal, sd, n = 40, volume = noise_volume) {
  withr::local_seed(141)
  data <- tibble::tibble(sample_id = seq_len(n))
  data$uv <- measure::new_measure_list(lapply(seq_len(n), function(i) {
    noise <- stats::rnorm(length(signal), sd = sd * max(signal))
    measure::new_measure_tbl(location = volume, value = signal + noise)
  }))
  data
}

noise_bake <- function(data, step, ...) {
  recipes::recipe(~., data = data) |>
    recipes::update_role(sample_id, new_role = "id") |>
    step(measures = "uv", ...) |>
    recipes::prep() |>
    suppressWarnings() |>
    recipes::bake(new_data = NULL) |>
    suppressWarnings()
}

test_that("oligomer steps count two species as noise rises", {
  signal <- noise_peak(0.05, 10) + noise_peak(0.95, 12)
  for (sd in c(0, 0.003, 0.01)) {
    data <- noise_rows(signal, sd)
    oligomer <- noise_bake(data, step_sec_oligomer, monomer_mw = 150000)
    expect_equal(mean(oligomer$oligo_species_count), 2, tolerance = 0.03)
    expect_lt(abs(mean(oligomer$oligo_monomer_pct) - 95), 0.7)
    expect_lt(abs(mean(oligomer$oligo_hmw_pct) - 5), 0.7)
    expect_lt(mean(oligomer$oligo_lmw_pct), 0.2)

    protein <- noise_bake(data, step_sec_protein, monomer_mw = 150000)
    expect_equal(mean(protein$protein_species_count), 2, tolerance = 0.03)
    expect_lt(abs(mean(protein$protein_hmw_oligo_pct) - 5), 0.7)
  }
})

test_that("a peak near the noise is found when enough points describe it", {
  # At 3% noise the 5% peak stands less than two noise SDs high. Sampling every
  # 0.02 mL leaves too few points to find it every time, but noise must still
  # not be counted as species.
  signal <- noise_peak(0.05, 10) + noise_peak(0.95, 12)
  sparse <- noise_bake(
    noise_rows(signal, 0.03),
    step_sec_oligomer,
    monomer_mw = 150000
  )
  expect_true(all(sparse$oligo_species_count >= 1))
  expect_lte(mean(sparse$oligo_species_count), 2.05)

  volume <- seq(6, 18, by = 0.005)
  fine <- noise_peak(0.05, 10, volume) + noise_peak(0.95, 12, volume)
  data <- noise_rows(fine, 0.03, volume = volume)
  oligomer <- noise_bake(data, step_sec_oligomer, monomer_mw = 150000)
  expect_lt(abs(mean(oligomer$oligo_species_count) - 2), 0.06)
  expect_lt(abs(mean(oligomer$oligo_hmw_pct) - 5), 0.7)
  protein <- noise_bake(data, step_sec_protein, monomer_mw = 150000)
  expect_lt(abs(mean(protein$protein_hmw_oligo_pct) - 5), 0.7)
})

test_that("aggregate percentages stay near the truth as noise rises", {
  signal <- noise_peak(0.02, 10) + noise_peak(0.98, 12)
  for (sd in c(0, 0.001, 0.003, 0.01)) {
    result <- noise_bake(
      noise_rows(signal, sd),
      step_sec_aggregates,
      method = "manual",
      monomer_start = 11,
      monomer_end = 13
    )
    expect_lt(abs(mean(result$purity_hmws) - 2), 0.3)
    expect_lt(abs(mean(result$purity_monomer) - 98), 0.5)
  }
})

test_that("automatic limits stay near the truth as noise rises", {
  signal <- noise_peak(0.02, 10) + noise_peak(0.98, 12)
  for (sd in c(0, 0.001, 0.003, 0.01)) {
    for (step in list(step_sec_aggregates, step_sec_protein)) {
      data <- noise_rows(signal, sd)
      result <- recipes::recipe(~., data = data) |>
        recipes::update_role(sample_id, new_role = "id") |>
        step(measures = "uv") |>
        recipes::prep() |>
        recipes::bake(new_data = NULL) |>
        expect_no_warning(class = "measure_sec_hidden_species")
      hmws <- result[[grep("hmws", names(result))]]
      expect_lt(abs(mean(hmws) - 2), 0.3)
    }
  }
})

test_that("noise that grows with the signal does not split the monomer", {
  # A quiet baseline says nothing about the noise at the top of the peak.
  time <- seq(8, 16, by = 0.002)
  peak <- exp(-(time - 12)^2 / (2 * 0.16^2))
  data <- tibble::tibble(sample_id = as.character(1:20))
  data$uv <- measure::new_measure_list(withr::with_seed(
    1,
    lapply(data$sample_id, function(id) {
      measure::new_measure_tbl(
        location = time,
        value = peak * (1 + stats::rnorm(length(time), 0, 0.02))
      )
    })
  ))
  result <- recipes::recipe(~., data = data) |>
    recipes::update_role(sample_id, new_role = "id") |>
    step_sec_aggregates(measures = "uv") |>
    recipes::prep() |>
    recipes::bake(new_data = NULL)
  expect_gt(min(result$purity_monomer), 99.5)
})

test_that("noise alone ahead of the monomer is not reported as aggregate", {
  result <- noise_bake(
    noise_rows(noise_peak(1, 12), 0.01),
    step_sec_aggregates,
    method = "manual",
    monomer_start = 11,
    monomer_end = 13
  )
  expect_lt(mean(result$purity_hmws), 0.1)
})

test_that("a buffer dip does not cancel fragment area", {
  signal <- noise_peak(0.95, 10) + noise_peak(0.05, 12.5)
  dip <- signal - noise_peak(0.05, 15)
  for (sd in c(0, 0.003)) {
    result <- noise_bake(
      noise_rows(dip, sd),
      step_sec_aggregates,
      method = "manual",
      monomer_start = 9,
      monomer_end = 11.3
    )
    expect_lt(abs(mean(result$purity_lmws) - 5), 0.4)
  }
})

test_that("noise outside the peaks cannot push percentages above 100", {
  data <- noise_rows(noise_peak(1, 12), 0.01)
  oligomer <- noise_bake(data, step_sec_oligomer, monomer_mw = 150000)
  protein <- noise_bake(data, step_sec_protein, monomer_mw = 150000)
  for (pct in list(
    oligomer$oligo_monomer_pct,
    protein$protein_monomer_oligo_pct
  )) {
    expect_length(pct, 40)
    expect_lte(max(pct), 100 + 1e-8)
    expect_gt(mean(pct), 99)
  }
})

test_that("manual peak limits work in either storage direction", {
  signal <- noise_peak(0.05, 10) + noise_peak(0.95, 12)
  data <- noise_rows(signal, 0, n = 1)
  data$uv <- measure::new_measure_list(list(
    measure::new_measure_tbl(rev(noise_volume), rev(signal))
  ))
  result <- noise_bake(
    data,
    step_sec_oligomer,
    monomer_mw = 150000,
    peak_detection = "manual",
    peaks = data.frame(start = c(9, 11), end = c(11, 13))
  )
  expect_equal(result$oligo_hmw_pct, 5, tolerance = 0.01)
  expect_equal(result$oligo_monomer_pct, 95, tolerance = 0.01)
})

test_that("elution stored from high to low gives the same percentages", {
  signal <- noise_peak(0.05, 10) + noise_peak(0.95, 12)
  forward <- noise_rows(signal, 0.003, n = 2)
  backward <- forward
  backward$uv <- measure::new_measure_list(lapply(forward$uv, function(m) {
    measure::new_measure_tbl(rev(m$location), rev(m$value))
  }))
  for (step in list(step_sec_aggregates, step_sec_oligomer, step_sec_protein)) {
    args <- if (identical(step, step_sec_aggregates)) {
      list()
    } else {
      list(monomer_mw = 150000)
    }
    bake <- function(data) {
      result <- do.call(noise_bake, c(list(data, step), args))
      result[setdiff(names(result), c("sample_id", "uv"))]
    }
    expect_equal(bake(backward), bake(forward), tolerance = 1e-8)
  }
})

test_that("a trace without signal gives missing percentages and a warning", {
  data <- noise_rows(0 * noise_volume, 0, n = 1)
  recipe <- recipes::recipe(~., data = data)
  expect_warning(
    result <- recipes::juice(recipes::prep(step_sec_aggregates(
      recipe,
      measures = "uv"
    ))),
    "No signal area"
  )
  expect_identical(result$purity_hmws, NA_real_)
  expect_identical(result$purity_monomer, NA_real_)

  oligomer <- noise_bake(data, step_sec_oligomer, monomer_mw = 150000)
  expect_identical(oligomer$oligo_monomer_pct, NA_real_)
})
