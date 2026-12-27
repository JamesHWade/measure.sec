# ==============================================================================
# Tests for QC functions
# ==============================================================================

test_that("measure_sec_resolution calculates USP resolution", {
  # Two peaks with known separation
  Rs <- measure_sec_resolution(
    retention_1 = 8.0,
    retention_2 = 10.0,
    width_1 = 0.5,
    width_2 = 0.5,
    method = "usp"
  )

  # Rs = 2 * (10 - 8) / (0.5 + 0.5) = 2 * 2 / 1 = 4
  expect_equal(Rs, 4.0)

  # Test with EP method
  Rs_ep <- measure_sec_resolution(
    retention_1 = 8.0,
    retention_2 = 10.0,
    width_1 = 0.5,
    width_2 = 0.5,
    method = "ep"
  )

  # Rs = 1.18 * 2 / 1 = 2.36
  expect_equal(Rs_ep, 2.36, tolerance = 0.01)
})

test_that("measure_sec_resolution handles reversed peak order", {
  Rs1 <- measure_sec_resolution(8.0, 10.0, 0.5, 0.5)
  Rs2 <- measure_sec_resolution(10.0, 8.0, 0.5, 0.5)

  expect_equal(Rs1, Rs2)
})

test_that("measure_sec_resolution rejects invalid inputs", {
  expect_error(measure_sec_resolution(8.0, 10.0, -0.5, 0.5), "positive")
  expect_error(measure_sec_resolution(8.0, 10.0, 0.5, 0), "positive")
})

test_that("measure_sec_plate_count calculates N correctly", {
  # Known example: retention = 10 min, width at half height = 0.5 min
  # N = 5.54 * (10/0.5)^2 = 5.54 * 400 = 2216
  N <- measure_sec_plate_count(
    retention = 10.0,
    width = 0.5,
    width_type = "half_height"
  )

  expect_equal(N, 2216, tolerance = 1)

  # Test baseline width method
  # N = 16 * (10/0.5)^2 = 16 * 400 = 6400
  N_baseline <- measure_sec_plate_count(
    retention = 10.0,
    width = 0.5,
    width_type = "baseline"
  )

  expect_equal(N_baseline, 6400)
})

test_that("measure_sec_plate_count calculates effective plates with dead time", {
  # With dead time = 2 min, effective retention = 8 min
  # N_eff = 5.54 * (8/0.5)^2 = 5.54 * 256 = 1418.24
  N_eff <- measure_sec_plate_count(
    retention = 10.0,
    width = 0.5,
    dead_time = 2.0
  )

  expect_equal(N_eff, 1418.24, tolerance = 1)
})

test_that("measure_sec_plate_count rejects invalid inputs", {
  expect_error(measure_sec_plate_count(-10, 0.5), "positive")
  expect_error(measure_sec_plate_count(10, 0), "positive")
  expect_error(measure_sec_plate_count(10, 0.5, dead_time = 15), "less than")
})

test_that("measure_sec_asymmetry calculates USP tailing factor", {
  # Leading = 0.2, Tailing = 0.3
  # USP Tf = (0.2 + 0.3) / (2 * 0.2) = 0.5 / 0.4 = 1.25
  Tf <- measure_sec_asymmetry(
    leading = 0.2,
    tailing = 0.3,
    method = "usp"
  )

  expect_equal(Tf, 1.25)
})

test_that("measure_sec_asymmetry calculates EP asymmetry factor", {
  # EP As = tailing / leading = 0.3 / 0.2 = 1.5
  As <- measure_sec_asymmetry(
    leading = 0.2,
    tailing = 0.3,
    method = "ep"
  )

  expect_equal(As, 1.5)
})

test_that("measure_sec_recovery calculates percent correctly", {
  recovery <- measure_sec_recovery(
    detected_mass = 0.195,
    injected_mass = 0.200
  )

  expect_equal(recovery, 97.5)
})

test_that("measure_sec_recovery rejects invalid inputs", {
  expect_error(measure_sec_recovery(-0.1, 0.2), "non-negative")
  expect_error(measure_sec_recovery(0.2, 0), "positive")
})

test_that("measure_sec_suitability performs comprehensive testing", {
  peaks <- data.frame(
    name = c("dimer", "monomer"),
    retention = c(8.5, 10.0),
    width = c(0.3, 0.35),
    area = c(5, 95)
  )

  sst <- measure_sec_suitability(
    peaks = peaks,
    reference_peaks = c("dimer", "monomer")
  )

  expect_s3_class(sst, "sec_suitability")
  expect_true("results" %in% names(sst))
  expect_true("passed" %in% names(sst))
  expect_true("resolution" %in% names(sst$results))
  expect_true("plate_count" %in% names(sst$results))
})

test_that("measure_sec_suitability print method works", {
  peaks <- data.frame(
    name = c("dimer", "monomer"),
    retention = c(8.5, 10.0),
    width = c(0.3, 0.35),
    area = c(5, 95)
  )

  sst <- measure_sec_suitability(peaks = peaks)

  expect_output(print(sst), "System Suitability")
  expect_output(print(sst), "plate")
})

test_that("measure_sec_suitability requires valid peaks data", {
  expect_error(
    measure_sec_suitability(peaks = "not a data frame"),
    "data frame"
  )

  expect_error(
    measure_sec_suitability(peaks = data.frame(x = 1)),
    "Missing"
  )
})

test_that("recovery requires independent mass evidence even with normalized areas", {
  p <- data.frame(retention = 10, width = 0.2, area = 100)
  recovery <- function(injected, detected = NULL) {
    measure_sec_suitability(
      peaks = p,
      injected_mass = injected,
      detected_mass = detected
    )
  }
  expect_true(recovery(0.2, 0.2)$passed)
  expect_equal(recovery(20, 0.2)$results$recovery$value, 1)
  expect_false(recovery(20, 0.2)$passed)
  for (s in list(recovery(0.2), recovery(NULL, 0.2))) {
    expect_false(s$passed)
    expect_true(is.na(s$results$recovery$value))
    expect_output(print(s), "INCOMPLETE")
    expect_output(summary(s), "INCOMPLETE")
  }
  for (bad in list(Inf, NA_real_, numeric(), 1:2, -1)) {
    expect_error(recovery(bad, 0.2), "positive")
    expect_error(recovery(0.2, bad), "non-negative")
  }
  expect_error(recovery(0, 0.2), "positive")
  expect_equal(recovery(0.2, 0)$results$recovery$value, 0)
})

test_that("resolution is paired within injections, and area precision is required", {
  p <- data.frame(
    name = c("A", "B", "B", "A"),
    replicate = c(1, 1, 2, 2),
    retention = c(10, 10.6, 10.59, 10.01),
    width = 0.2,
    area = c(10, 90, 90, 10)
  )
  assess <- function(tbl, pair = c("A", "B")) {
    measure_sec_suitability(peaks = tbl, reference_peaks = pair)
  }
  good <- assess(p)
  expect_true(good$passed)
  expect_equal(
    good$results$resolution$value,
    measure_sec_resolution(10.01, 10.59, 0.2, 0.2, width_type = "half_height")
  )
  expect_equal(good$results$area_rsd$value, 0)
  expect_output(print(good), "PASSED")
  expect_output(summary(good), "PASSED")
  close <- p
  close$retention[3] <- 10.4
  expect_false(assess(close)$results$resolution$passed)
  for (tbl in list(p[-1, ], rbind(p, p[1, ]), p[setdiff(names(p), "name")])) {
    expect_false(assess(tbl)$passed)
    expect_true(is.na(assess(tbl)$results$resolution$value))
  }
  expect_false(assess(p, c("A", "absent"))$passed)
  expect_error(assess(p, c("A", "A")), "distinct")
  p <- p[c(1, 4), ]
  p$area <- c(10, 90)
  bad <- assess(p, NULL)
  expect_equal(bad$results$area_rsd$value, 113.14)
  expect_false(bad$passed)
  expect_false(
    measure_sec_suitability(
      peaks = p,
      criteria = list(plate_count_min = 1000)
    )$passed
  )
  expect_error(
    measure_sec_suitability(
      peaks = p,
      criteria = list(area_rsd_max = NA_real_)
    ),
    "finite"
  )
  expect_output(print(bad), "area rsd.*FAIL")
  expect_output(summary(bad), "FAILED")
  for (tbl in list(
    p[1, ],
    transform(p, area = 0),
    transform(p, area = c(NA, 10)),
    transform(p, area = NULL),
    transform(p, replicate = 1)
  )) {
    incomplete <- assess(tbl, NULL)
    expect_false(incomplete$passed)
    expect_true(is.na(incomplete$results$area_rsd$value))
    expect_output(print(incomplete), "INCOMPLETE")
  }
})

test_that("a missing reference does not hide failures in other injections or peaks", {
  p <- data.frame(
    name = c("A", "B", "A"),
    replicate = c(1, 1, 2),
    retention = c(10, 10.1, 10),
    width = 0.2,
    area = c(10, 90, 10)
  )
  s <- measure_sec_suitability(peaks = p, reference_peaks = c("A", "B"))
  expect_equal(s$status, "FAILED")
  expect_false(s$results$resolution$passed)
  expect_equal(s$results$resolution$value, 0.295)
  expect_output(print(s), "resolution.*0.295.*incomplete.*FAIL")
  expect_output(summary(s), "Overall: FAILED")
  p$area[3] <- 90
  s <- measure_sec_suitability(peaks = p)
  expect_equal(s$status, "FAILED")
  expect_false(s$results$area_rsd$passed)
  expect_equal(s$results$area_rsd$value, 113.14)
  expect_output(print(s), "area rsd.*113.14.*incomplete.*FAIL")
})

test_that("unrelated unnamed peaks cannot mask a measured decision", {
  peaks <- data.frame(
    name = c("A", "B", NA),
    retention = c(10, 10.1, 12),
    width = 0.2
  )
  assess <- function(p) {
    measure_sec_suitability(peaks = p, reference_peaks = c("A", "B"))
  }
  bad <- assess(peaks)
  expect_equal(bad$results$resolution$value, 0.295)
  expect_equal(bad$status, "FAILED")
  peaks$retention[2] <- 11
  expect_true(assess(peaks)$passed)

  repeated <- rbind(
    transform(peaks, replicate = 1, area = c(10, 50, 5)),
    transform(peaks, replicate = 2, area = c(90, 50, 5))
  )
  result <- assess(repeated)
  expect_true(result$results$resolution$passed)
  expect_equal(result$results$area_rsd$value, 113.14)
  expect_equal(result$status, "FAILED")
  repeated$area[4] <- 10
  expect_equal(assess(repeated)$status, "INCOMPLETE")
})

test_that("a missing area does not change the main peak used for plate count and tailing", {
  peaks <- data.frame(
    retention = c(8, 10, 12),
    width = c(0.2, 0.5, 0.2),
    area = c(5, 90, NA_real_),
    leading = 0.1,
    tailing = c(0.1, 0.3, 0.1)
  )
  for (unavailable in c(NA_real_, NaN, Inf, -Inf)) {
    peaks$area[3] <- unavailable
    result <- measure_sec_suitability(peaks = peaks)
    expect_equal(result$status, "FAILED")
    expect_equal(result$results$plate_count$value, 2216)
    expect_equal(result$results$tailing_factor$value, 2)
  }
  peaks$area <- NA_real_
  fallback <- measure_sec_suitability(peaks = peaks)
  expect_equal(fallback$results$plate_count$value, 8864)
  expect_equal(fallback$results$tailing_factor$value, 1)
})
