# Extract Slice-by-Slice SEC Data

Extracts point-by-point (slice) data from SEC analysis results, creating
a long-format table suitable for export or further analysis.

## Usage

``` r
measure_sec_slice_table(
  data,
  measures = NULL,
  sample_id = NULL,
  include_location = TRUE,
  pivot = FALSE
)
```

## Arguments

- data:

  A data frame containing SEC results with measure columns.

- measures:

  Character vector of measure column names to include. If `NULL`,
  includes all measure columns found.

- sample_id:

  Column name containing sample identifiers. If `NULL`, uses row
  numbers.

- include_location:

  Logical. Include the location (time/volume) column? Default is `TRUE`.

- pivot:

  Logical. Pivot measures to wide format (one column per measure)?
  Default is `FALSE` (long format).

## Value

A tibble with slice-by-slice data:

- sample_id:

  Sample identifier

- slice:

  Slice index (1, 2, 3, ...)

- location:

  Elution time or volume

- measure:

  Measure column name (if pivot = FALSE)

- value:

  Signal value (if pivot = FALSE)

- \<measure_names\>:

  Individual measure columns (if pivot = TRUE)

## Details

This function extracts the raw slice data from processed SEC
chromatograms, making it easy to:

- Export to CSV/Excel for external analysis

- Create custom plots

- Perform slice-level calculations

- Compare samples point-by-point

**Typical Slice Data Columns:**

- Retention time/volume (location)

- Concentration (from RI or UV)

- Molecular weight (from calibration or MALS)

- Intrinsic viscosity (from viscometer)

- Radius of gyration (from MALS angles)

- Composition (from UV/RI ratio)

## See also

Other sec-export:
[`measure_sec_compare()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_compare.md),
[`measure_sec_report()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_report.md),
[`measure_sec_summary_table()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_summary_table.md)

## Examples

``` r
library(recipes)
library(measure)

# One polystyrene sample
run <- subset(sec_triple_detect, sample_id == "PS-100K")
standards <- data.frame(
  retention = sec_ps_standards$retention_time,
  log_mw = sec_ps_standards$log_mp
)

# Process SEC data
processed <- recipe(ri_signal + elution_time ~ sample_id, data = run) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_sec_baseline(measures = "ri") |>
  step_sec_conventional_cal(standards = standards, extrapolation = "none") |>
  prep() |>
  bake(new_data = NULL)
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.

# Extract slice table (long format)
slices <- measure_sec_slice_table(
  processed,
  measures = "ri",
  sample_id = "sample_id"
)
head(slices)
#> # A tibble: 6 × 5
#>   sample_id slice location measure     value
#>   <chr>     <int>    <dbl> <chr>       <dbl>
#> 1 PS-100K       1     5    ri      -0.000442
#> 2 PS-100K       2     5.01 ri       0.000450
#> 3 PS-100K       3     5.02 ri       0.000146
#> 4 PS-100K       4     5.03 ri      -0.000342
#> 5 PS-100K       5     5.04 ri       0.000220
#> 6 PS-100K       6     5.05 ri      -0.000823

# Extract slice table (wide format)
slices_wide <- measure_sec_slice_table(
  processed,
  measures = c("ri", "mw"),
  sample_id = "sample_id",
  pivot = TRUE
)
head(slices_wide)
#> # A tibble: 6 × 5
#>   sample_id slice location        ri    mw
#>   <chr>     <int>    <dbl>     <dbl> <dbl>
#> 1 PS-100K       1     5    -0.000442    NA
#> 2 PS-100K       2     5.01  0.000450    NA
#> 3 PS-100K       3     5.02  0.000146    NA
#> 4 PS-100K       4     5.03 -0.000342    NA
#> 5 PS-100K       5     5.04  0.000220    NA
#> 6 PS-100K       6     5.05 -0.000823    NA

# Export to CSV
file <- tempfile(fileext = ".csv")
write.csv(slices, file, row.names = FALSE)
```
