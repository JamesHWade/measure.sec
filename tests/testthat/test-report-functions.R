# ==============================================================================
# Tests for report generation functions
# ==============================================================================

test_that("list_sec_templates returns available templates", {
  templates <- list_sec_templates()

  expect_s3_class(templates, "tbl_df")
  expect_true("template" %in% names(templates))
  expect_true("description" %in% names(templates))
  expect_true("formats" %in% names(templates))
  expect_equal(nrow(templates), 3)
  expect_true("standard" %in% templates$template)
  expect_true("detailed" %in% templates$template)
  expect_true("qc" %in% templates$template)
})

test_that("get_sec_template finds templates", {
  skip_on_cran()

  # Standard template
  path <- get_sec_template("standard")
  expect_true(file.exists(path))
  expect_true(grepl("\\.qmd$", path))

  # Detailed template
  path <- get_sec_template("detailed")
  expect_true(file.exists(path))

  # QC template
  path <- get_sec_template("qc")
  expect_true(file.exists(path))
})

test_that("get_sec_template validates template name", {
  expect_error(
    get_sec_template("nonexistent"),
    "should be one of"
  )
})

test_that("measure_sec_report errors without quarto package", {
  skip_if(rlang::is_installed("quarto"), "quarto is installed")

  test_data <- tibble::tibble(sample_id = "A")

  expect_error(
    measure_sec_report(test_data),
    "Package.*quarto.*is required"
  )
})

test_that("measure_sec_report validates data input", {
  skip_if_not_installed("quarto")
  skip_if(!nzchar(Sys.which("quarto")), "Quarto CLI not found")

  expect_error(
    measure_sec_report("not a data frame"),
    "must be a data frame"
  )
})

test_that("measure_sec_report validates template argument", {
  skip_if_not_installed("quarto")
  skip_if(!nzchar(Sys.which("quarto")), "Quarto CLI not found")

  test_data <- tibble::tibble(sample_id = "A")

  expect_error(
    measure_sec_report(test_data, template = "invalid"),
    "should be one of"
  )
})

test_that("measure_sec_report validates output_format argument", {
  skip_if_not_installed("quarto")
  skip_if(!nzchar(Sys.which("quarto")), "Quarto CLI not found")

  test_data <- tibble::tibble(sample_id = "A")

  expect_error(
    measure_sec_report(test_data, output_format = "rtf"),
    "should be one of"
  )
})

# ==============================================================================
# Render tests. Quarto loads the installed measure.sec, so install the version
# under test first. The "Report rendering" workflow does this on every PR:
#   R CMD INSTALL .
#   RUN_QUARTO_TESTS=true Rscript -e 'testthat::test_file(
#     "tests/testthat/test-report-functions.R",
#     package = "measure.sec", load_package = "installed")'
# ==============================================================================

skip_unless_rendering <- function() {
  skip_if(
    !identical(Sys.getenv("RUN_QUARTO_TESTS"), "true"),
    "Quarto render tests disabled (set RUN_QUARTO_TESTS=true to enable)"
  )
}

report_data <- function() {
  volume <- seq(8, 18, by = 0.05)
  curves <- function(...) {
    measure::new_measure_list(lapply(list(...), function(value) {
      measure::new_measure_tbl(location = volume, value = value)
    }))
  }
  data <- tibble::tibble(sample_id = c("Batch A", "Batch B"))
  data$ri <- curves(dnorm(volume, 13, 0.5), dnorm(volume, 12, 0.7))
  data$uv <- curves(dnorm(volume, 13, 0.5) * 2, dnorm(volume, 12, 0.7) * 2)
  data$rg <- curves(10^(4 - 0.2 * volume), 10^(4 - 0.2 * volume))

  standards <- data.frame(retention = c(9, 11, 13, 15, 17))
  standards$log_mw <- 10 - 0.35 * standards$retention
  recipes::recipe(~., data = data) |>
    recipes::update_role(sample_id, new_role = "id") |>
    step_sec_conventional_cal(
      measures = "ri",
      standards = standards,
      fit_type = "linear"
    ) |>
    step_sec_mw_averages(measures = "ri", mw_col = "mw") |>
    recipes::prep() |>
    suppressWarnings() |>
    recipes::bake(new_data = NULL) |>
    suppressWarnings()
}

render_report <- function(data, ...) {
  output <- withr::local_tempfile(fileext = ".html")
  result <- measure_sec_report(
    data,
    output_file = output,
    sample_id = "sample_id",
    open = FALSE,
    quiet = TRUE,
    ...
  )
  expect_equal(result, output)
  html <- paste(readLines(output, warn = FALSE), collapse = "\n")
  # Leave out the embedded styles and scripts
  sub("^.*?<main", "<main", html)
}

count_figures <- function(html) {
  lengths(regmatches(html, gregexpr('src="data:image/png', html, fixed = TRUE)))
}

test_that("the standard report shows its results and both plots", {
  skip_unless_rendering()
  data <- report_data()
  html <- render_report(data, template = "standard", title = "Test Report")

  expect_true(grepl("Test Report", html, fixed = TRUE))
  expect_true(grepl("Batch B", html, fixed = TRUE))
  mw <- format(round(data$mw_mw[[1]]), big.mark = ",")
  expect_true(grepl(mw, html, fixed = TRUE))
  expect_false(grepl("not available", html, fixed = TRUE))
  expect_equal(count_figures(html), 2)
})

test_that("the detailed report shows every plot and the slice table", {
  skip_unless_rendering()
  html <- render_report(
    report_data(),
    template = "detailed",
    include_slice_table = TRUE
  )

  expect_false(grepl("not available", html, fixed = TRUE))
  expect_equal(count_figures(html), 5)
  expect_true(grepl("Slice-by-slice SEC data", html, fixed = TRUE))
})

test_that("the QC report shows its plots and fills in missing specifications", {
  skip_unless_rendering()
  data <- report_data()
  data$plate_count <- 12000
  data$asymmetry <- 9
  html <- render_report(
    data,
    template = "qc",
    specs = list(plate_count_min = 11000)
  )

  expect_false(grepl("not available", html, fixed = TRUE))
  expect_equal(count_figures(html), 2)
  expect_true(grepl("11,000", html, fixed = TRUE))
  expect_true(grepl(">PASS<", html, fixed = TRUE))
  expect_true(grepl(">FAIL<", html, fixed = TRUE))
})

test_that("reports can leave out plots", {
  skip_unless_rendering()
  html <- render_report(
    report_data(),
    template = "standard",
    include_plots = FALSE
  )
  expect_equal(count_figures(html), 0)
})

test_that("reports find every detector name the plots support", {
  curve <- measure::new_measure_list(list(
    measure::new_measure_tbl(location = 1:5, value = c(0, 1, 2, 1, 0))
  ))
  detectors <- c(
    "ri",
    "uv",
    "mals",
    "lals",
    "rals",
    "visc",
    "viscometer",
    "dad",
    "dls"
  )
  data <- tibble::tibble(sample_id = "a", rg = curve)
  data[detectors] <- rep(list(curve), length(detectors))
  expect_setequal(.sec_report_signals(data), detectors)
})

test_that("report chromatograms identify both the sample and the detector", {
  data <- report_data()
  for (id in list("sample_id", NULL)) {
    plot <- .sec_report_chromatogram(data, c("ri", "uv"), id)
    built <- ggplot2::ggplot_build(plot)
    curves <- unique(built$data[[1]][c("PANEL", "group", "colour")])
    expect_equal(nrow(curves), 4)
    expect_equal(nrow(unique(curves[c("PANEL", "colour")])), 4)
    expect_equal(levels(factor(built$layout$layout$measure)), c("ri", "uv"))
  }
  single <- ggplot2::ggplot_build(.sec_report_chromatogram(data, "ri"))
  expect_equal(nrow(single$layout$layout), 1)
  expect_length(unique(single$data[[1]]$colour), 2)
})
