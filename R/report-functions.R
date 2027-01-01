# ==============================================================================
# SEC Report Generation Functions
#
# Quarto-based report generation for SEC analysis results
# ==============================================================================

#' Generate SEC Analysis Report
#'
#' Creates a comprehensive report from SEC analysis results using Quarto
#' templates. Reports can be generated in HTML, PDF, or Word format.
#'
#' @param data A data frame containing SEC results with measure columns,
#'   typically from a baked recipe.
#' @param template Report template to use: `"standard"` (default), `"detailed"`,
#'   or `"qc"`. See Details.
#' @param output_format Output format: `"html"` (default), `"pdf"`, or `"docx"`.
#' @param output_file Path for the output file. If `NULL` (default), creates
#'   a file in the current working directory with an auto-generated name.
#' @param title Report title. Default varies by template.
#' @param author Report author. Default is empty.
#' @param sample_id Column name containing sample identifiers.
#' @param include_plots Logical. Include visualizations? Default is `TRUE`.
#' @param include_slice_table Logical. Include slice-by-slice data table?
#'
#'   Default is `FALSE`. Only used with `"detailed"` template.
#' @param specs Named list of QC specifications for the `"qc"` template.
#'   See Details.
#' @param open Logical. Open the report after generation? Default is `TRUE`
#'   for interactive sessions.
#' @param quiet Logical. Suppress Quarto output messages? Default is `FALSE`.
#'
#' @return Invisibly returns the path to the generated report file.
#'
#' @details
#' ## Templates
#'
#' Three report templates are available:
#'
#' **`"standard"`** (default):
#' - Molecular weight summary table
#' - Chromatogram overlay
#' - Molecular weight distribution plot
#'
#' **`"detailed"`**:
#' - All content from standard template
#' - Multi-detector overlay
#' - Conformation plot (if MALS data available)
#' - Optional slice data table
#' - Analysis metadata
#'
#' **`"qc"`** (Quality Control):
#' - System suitability metrics with pass/fail status
#' - Plate count, asymmetry, and resolution tests
#' - Calibration verification
#' - Acceptance criteria summary
#'
#' ## QC Specifications
#'
#' For the `"qc"` template, you can provide custom specifications:
#' ```r
#' specs = list(
#'   plate_count_min = 10000,
#'   asymmetry_min = 0.8,
#'   asymmetry_max = 1.5,
#'   resolution_min = 1.5,
#'   recovery_min = 95,
#'   recovery_max = 105
#' )
#' ```
#'
#' ## Requirements
#'
#' - Quarto must be installed on your system
#' - The `quarto` R package must be installed
#' - For PDF output, a LaTeX distribution is required
#'
#' @family sec-export
#' @export
#'
#' @examples
#' library(recipes)
#' library(measure)
#'
#' # Two polystyrene samples
#' runs <- subset(sec_triple_detect, sample_id %in% c("PS-50K", "PS-100K"))
#' standards <- data.frame(
#'   retention = sec_ps_standards$retention_time,
#'   log_mw = sec_ps_standards$log_mp
#' )
#'
#' # Baseline, integration limits and a molecular weight for each reading
#' processed <- recipe(ri_signal + elution_time ~ sample_id, data = runs) |>
#'   update_role(sample_id, new_role = "id") |>
#'   step_measure_input_long(
#'     ri_signal,
#'     location = vars(elution_time),
#'     col_name = "ri"
#'   ) |>
#'   step_sec_baseline(measures = "ri") |>
#'   step_sec_integration_window(measures = "ri") |>
#'   step_sec_conventional_cal(standards = standards, extrapolation = "none") |>
#'   step_sec_mw_averages(measures = "ri") |>
#'   prep() |>
#'   bake(new_data = NULL)
#'
#' \donttest{
#' # Each report takes a few seconds and needs Quarto
#' if (requireNamespace("quarto", quietly = TRUE) && nzchar(Sys.which("quarto"))) {
#'   # Standard HTML report
#'   measure_sec_report(
#'     processed,
#'     output_file = tempfile(fileext = ".html"),
#'     title = "Polymer Characterization Results",
#'     author = "Lab Analyst",
#'     sample_id = "sample_id"
#'   )
#'
#'   # QC report with custom specifications
#'   measure_sec_report(
#'     sec_system_suitability,
#'     template = "qc",
#'     output_file = tempfile(fileext = ".html"),
#'     specs = list(plate_count_min = 15000)
#'   )
#' }
#' }
measure_sec_report <- function(
  data,
  template = c("standard", "detailed", "qc"),
  output_format = c("html", "pdf", "docx"),
  output_file = NULL,
  title = NULL,
  author = "",
  sample_id = NULL,
  include_plots = TRUE,
  include_slice_table = FALSE,
  specs = NULL,
  open = interactive(),
  quiet = FALSE
) {
  # Check for quarto package
  if (!rlang::is_installed("quarto")) {
    cli::cli_abort(
      c(
        "Package {.pkg quarto} is required for report generation.",
        "i" = "Install it with {.code install.packages(\"quarto\")}"
      )
    )
  }

  # Check that Quarto CLI is available
  if (!nzchar(Sys.which("quarto"))) {
    cli::cli_abort(
      c(
        "Quarto CLI is not installed or not found in PATH.",
        "i" = "Install Quarto from {.url https://quarto.org/docs/get-started/}"
      )
    )
  }

  # Validate inputs
  if (!is.data.frame(data)) {
    cli::cli_abort("{.arg data} must be a data frame.")
  }

  template <- match.arg(template)
  output_format <- match.arg(output_format)

  # Set default title based on template

  if (is.null(title)) {
    title <- switch(
      template,
      standard = "SEC Analysis Report",
      detailed = "SEC Analysis Report - Detailed",
      qc = "SEC System Suitability Report"
    )
  }

  # Get template file path
  template_file <- get_sec_template(template)

  # Render in a directory of its own, so files from other reports or an output
  # path inside tempdir() cannot collide with it
  output_dir <- tempfile("sec_report_")
  dir.create(output_dir)
  on.exit(unlink(output_dir, recursive = TRUE), add = TRUE)

  # Copy template to temp directory for rendering
  temp_qmd <- file.path(output_dir, paste0("sec_report_", template, ".qmd"))
  if (!file.copy(template_file, temp_qmd, overwrite = TRUE)) {
    cli::cli_abort(
      c(
        "Failed to copy template to temporary directory.",
        "i" = "Template: {.file {template_file}}",
        "i" = "Destination: {.file {temp_qmd}}",
        "i" = "Check disk space and permissions."
      )
    )
  }

  # Determine output file name
  if (is.null(output_file)) {
    timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
    output_file <- file.path(
      getwd(),
      paste0("sec_report_", template, "_", timestamp, ".", output_format)
    )
  }

  # Ensure output directory exists
  output_dir_final <- dirname(output_file)
  if (!dir.exists(output_dir_final)) {
    dir.create(output_dir_final, recursive = TRUE)
  }

  # Quarto passes parameters as YAML, which cannot hold measure columns, so the
  # template reads the data from a file
  data_file <- file.path(output_dir, "data.rds")
  signals <- .sec_report_signals(data)
  saveRDS(
    list(
      data = data,
      signals = signals,
      chromatogram = if (include_plots) {
        tryCatch(
          .sec_report_chromatogram(data, signals, sample_id),
          error = identity
        )
      },
      calibration = if (template == "qc" && include_plots) {
        tryCatch(.sec_report_calibration_plot(data), error = identity)
      }
    ),
    data_file
  )

  # Build execute_params
  execute_params <- list(
    title = title,
    author = author,
    data_file = normalizePath(data_file, winslash = "/"),
    sample_id = sample_id,
    include_plots = include_plots
  )

  # Add template-specific params
  if (template == "detailed") {
    execute_params$include_slice_table <- include_slice_table
    execute_params$include_summary <- TRUE
  } else if (template == "qc") {
    execute_params$specs <- specs
  } else {
    execute_params$include_summary <- TRUE
  }

  # Render the report
  cli::cli_progress_step("Generating {template} report...")

  tryCatch(
    {
      quarto::quarto_render(
        input = temp_qmd,
        output_format = output_format,
        output_file = basename(output_file),
        execute_params = execute_params,
        quiet = quiet
      )

      # Move output to final destination
      # Quarto renders to basename(output_file) in output_dir
      rendered_file <- file.path(output_dir, basename(output_file))

      if (!file.exists(rendered_file)) {
        cli::cli_abort(
          c(
            "Report rendering succeeded but output file not found.",
            "i" = "Expected file: {.file {rendered_file}}",
            "i" = "This may indicate a Quarto version incompatibility."
          )
        )
      }

      if (!file.copy(rendered_file, output_file, overwrite = TRUE)) {
        cli::cli_abort(
          c(
            "Failed to copy rendered report to final destination.",
            "i" = "Source: {.file {rendered_file}}",
            "i" = "Destination: {.file {output_file}}",
            "i" = "Check disk space and permissions."
          )
        )
      }
    },
    error = function(e) {
      cli::cli_abort(
        c(
          "Report generation failed.",
          "i" = "Error: {e$message}",
          "i" = "Ensure Quarto is properly installed and the data format is correct."
        )
      )
    }
  )

  cli::cli_alert_success("Report saved to {.file {output_file}}")

  # Open if requested
  if (open && file.exists(output_file)) {
    utils::browseURL(output_file)
  }

  invisible(output_file)
}

#' Get Path to SEC Report Template
#'
#' Returns the file path to a built-in SEC report template.
#'
#' @param template Template name: `"standard"`, `"detailed"`, or `"qc"`.
#'
#' @return Character string with the file path to the template.
#'
#' @keywords internal
#' @export
get_sec_template <- function(template = c("standard", "detailed", "qc")) {
  template <- match.arg(template)

  template_name <- paste0("sec_report_", template, ".qmd")

  template_path <- system.file(
    "templates",
    template_name,
    package = "measure.sec"
  )

  if (!nzchar(template_path) || !file.exists(template_path)) {
    cli::cli_abort(
      c(
        "Template {.val {template}} not found.",
        "i" = "Available templates: standard, detailed, qc"
      )
    )
  }

  template_path
}

#' List Available SEC Report Templates
#'
#' Lists all available report templates with descriptions.
#'
#' @return A tibble with template names and descriptions.
#'
#' @export
#'
#' @examples
#' list_sec_templates()
list_sec_templates <- function() {
  tibble::tibble(
    template = c("standard", "detailed", "qc"),
    description = c(
      "Summary table, chromatogram, and MWD plot",
      "All plots, multi-detector view, optional slice data",
      "System suitability with pass/fail metrics"
    ),
    formats = rep("html, pdf, docx", 3)
  )
}

#' Detector signals to show in a report
#'
#' Results also hold calculated curves such as molecular weight, which do not
#' share an axis with the signals. Named detectors come first. Without any, every
#' measure column except a molecular-weight curve is used.
#' @noRd
.sec_report_signals <- function(data) {
  available <- find_measure_cols(data)
  detectors <- "^(ri|uv|mals|lals|rals|visc|viscometer|dad|dls|dp)([^a-z]|$)"
  named <- grepv(detectors, available, ignore.case = TRUE)
  calculated <- "(^|_)(mw|rg|rh)(_|$)"
  named <- grepv(calculated, named, ignore.case = TRUE, invert = TRUE)
  if (length(named) > 0) {
    return(named)
  }
  is_mw <- vapply(
    available,
    function(col) {
      col == "mw" || !is.null(attr(data[[col]], "sec_mw_curve", exact = TRUE))
    },
    logical(1)
  )
  available[!is_mw]
}

#' Chromatogram for a report
#'
#' Color identifies the sample. Each detector has a panel and scale of its own,
#' so curves stay traceable with several samples and several detectors.
#' @noRd
.sec_report_chromatogram <- function(data, signals, sample_id = NULL) {
  plot_sec_chromatogram(
    data,
    measures = signals,
    sample_id = sample_id,
    facet_by = if (length(signals) > 1) "measure" else "none",
    color_by = "sample"
  ) +
    ggplot2::labs(color = "Sample")
}

#' Calibration plot for a QC report
#'
#' Plots the standards when `data` is a table of standards. Otherwise plots the
#' calibration that was applied to the first sample.
#' @noRd
.sec_report_calibration_plot <- function(data) {
  if (all(c("retention_time", "log_mp") %in% names(data))) {
    return(plot_sec_calibration(data))
  }
  if (!"mw" %in% find_measure_cols(data)) {
    cli::cli_abort(
      "The data hold no standards or calibrated {.field mw} curve."
    )
  }
  curve <- data[["mw"]][[1]]
  applied <- data.frame(
    location = curve$location,
    log_mw = .sec_plot_log_mw(curve$value, .sec_plot_mw_scale(data[["mw"]]))
  )
  applied <- applied[is.finite(applied$log_mw), ]
  ggplot2::ggplot(
    applied,
    ggplot2::aes(x = .data$location, y = .data$log_mw)
  ) +
    ggplot2::geom_line(color = "blue", linewidth = 1) +
    ggplot2::labs(
      x = "Elution position",
      y = expression(log[10](M)),
      title = "Calibration applied to the first sample"
    )
}
