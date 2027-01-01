# Generate SEC Analysis Report

Creates a comprehensive report from SEC analysis results using Quarto
templates. Reports can be generated in HTML, PDF, or Word format.

## Usage

``` r
measure_sec_report(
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
)
```

## Arguments

- data:

  A data frame containing SEC results with measure columns, typically
  from a baked recipe.

- template:

  Report template to use: `"standard"` (default), `"detailed"`, or
  `"qc"`. See Details.

- output_format:

  Output format: `"html"` (default), `"pdf"`, or `"docx"`.

- output_file:

  Path for the output file. If `NULL` (default), creates a file in the
  current working directory with an auto-generated name.

- title:

  Report title. Default varies by template.

- author:

  Report author. Default is empty.

- sample_id:

  Column name containing sample identifiers.

- include_plots:

  Logical. Include visualizations? Default is `TRUE`.

- include_slice_table:

  Logical. Include slice-by-slice data table?

  Default is `FALSE`. Only used with `"detailed"` template.

- specs:

  Named list of QC specifications for the `"qc"` template. See Details.

- open:

  Logical. Open the report after generation? Default is `TRUE` for
  interactive sessions.

- quiet:

  Logical. Suppress Quarto output messages? Default is `FALSE`.

## Value

Invisibly returns the path to the generated report file.

## Details

### Templates

Three report templates are available:

**`"standard"`** (default):

- Molecular weight summary table

- Chromatogram overlay

- Molecular weight distribution plot

**`"detailed"`**:

- All content from standard template

- Multi-detector overlay

- Conformation plot (if MALS data available)

- Optional slice data table

- Analysis metadata

**`"qc"`** (Quality Control):

- System suitability metrics with pass/fail status

- Plate count, asymmetry, and resolution tests

- Calibration verification

- Acceptance criteria summary

### QC Specifications

For the `"qc"` template, you can provide custom specifications:

    specs = list(
      plate_count_min = 10000,
      asymmetry_min = 0.8,
      asymmetry_max = 1.5,
      resolution_min = 1.5,
      recovery_min = 95,
      recovery_max = 105
    )

### Requirements

- Quarto must be installed on your system

- The `quarto` R package must be installed

- For PDF output, a LaTeX distribution is required

## See also

Other sec-export:
[`measure_sec_compare()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_compare.md),
[`measure_sec_slice_table()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_slice_table.md),
[`measure_sec_summary_table()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_summary_table.md)

## Examples

``` r
library(recipes)
library(measure)

# Two polystyrene samples
runs <- subset(sec_triple_detect, sample_id %in% c("PS-50K", "PS-100K"))
standards <- data.frame(
  retention = sec_ps_standards$retention_time,
  log_mw = sec_ps_standards$log_mp
)

# Baseline, integration limits and a molecular weight for each reading
processed <- recipe(ri_signal + elution_time ~ sample_id, data = runs) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_sec_baseline(measures = "ri") |>
  step_sec_integration_window(measures = "ri") |>
  step_sec_conventional_cal(standards = standards, extrapolation = "none") |>
  step_sec_mw_averages(measures = "ri") |>
  prep() |>
  bake(new_data = NULL)
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.

# \donttest{
# Each report takes a few seconds and needs Quarto
if (requireNamespace("quarto", quietly = TRUE) && nzchar(Sys.which("quarto"))) {
  # Standard HTML report
  measure_sec_report(
    processed,
    output_file = tempfile(fileext = ".html"),
    title = "Polymer Characterization Results",
    author = "Lab Analyst",
    sample_id = "sample_id"
  )

  # QC report with custom specifications
  measure_sec_report(
    sec_system_suitability,
    template = "qc",
    output_file = tempfile(fileext = ".html"),
    specs = list(plate_count_min = 15000)
  )
}
# }
```
