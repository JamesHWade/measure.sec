# Compare Multiple SEC Samples

Compares SEC analysis results across multiple samples, providing a
summary table of key metrics and optional overlay plots.

## Usage

``` r
measure_sec_compare(
  ...,
  samples = NULL,
  metrics = c("mw_averages", "mwd", "branching"),
  plot = TRUE,
  reference = 1,
  digits = 2
)
```

## Arguments

- ...:

  Data frames containing SEC results. Each should be a baked recipe
  output with measure columns (MW, concentration, etc.).

- samples:

  Character vector of sample names. If `NULL`, uses names from `...` or
  generates sequential names ("Sample 1", "Sample 2", etc.).

- metrics:

  Character vector specifying which metrics to compare. Options:

  - `"mw_averages"`: Mn, Mw, Mz, dispersity

  - `"mwd"`: Molecular weight distribution overlap

  - `"branching"`: Branching metrics (if available)

  Default includes all available metrics.

- plot:

  Logical. Generate MWD comparison plot? Default is `TRUE`. Note: Plot
  is only generated when `"mwd"` is included in `metrics`.

- reference:

  Integer or character. Which sample to use as reference for percent
  differences. Default is `1` (first sample).

- digits:

  Integer. Number of decimal places for numeric values. Default is `2`.
  Must be non-negative.

## Value

A list of class `sec_comparison` containing:

- summary:

  Tibble with comparison metrics for all samples

- differences:

  Tibble with absolute and percent differences vs reference

- plot:

  ggplot2 object (if `plot = TRUE` and `"mwd"` in `metrics`), otherwise
  `NULL`

- samples:

  Character vector of sample names

- reference:

  Name of reference sample

## Details

This function is useful for:

- Batch-to-batch comparison

- Stability studies

- Process optimization

- Quality control

**Input Data Handling:**

When input data frames contain multiple rows (e.g., multiple
injections), numeric metrics are averaged across rows. For single-row
data frames (typical for processed SEC results), values are used
directly.

The function recognizes molecular weight columns with either naming
convention: prefixed (`mw_mn`, `mw_mw`, `mw_mz`, `mw_dispersity`) or
standard (`Mn`, `Mw`, `Mz`, `dispersity`).

**Comparison Metrics:**

*MW Averages:* Compares Mn, Mw, Mz, and dispersity with absolute and
percent differences from the reference sample.

*MWD Overlay:* Creates overlaid MWD plots showing distribution
differences. Useful for detecting bimodality, tailing, or distribution
shifts.

*Branching:* Compares branching index and frequency if available from
triple-detection data.

## See also

Other sec-export:
[`measure_sec_report()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_report.md),
[`measure_sec_slice_table()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_slice_table.md),
[`measure_sec_summary_table()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_summary_table.md)

## Examples

``` r
library(recipes)
library(measure)

standards <- data.frame(
  retention = sec_ps_standards$retention_time,
  log_mw = sec_ps_standards$log_mp
)

# Process each batch the same way
process <- function(id) {
  run <- subset(sec_triple_detect, sample_id == id)
  recipe(ri_signal + elution_time ~ sample_id, data = run) |>
    update_role(sample_id, new_role = "id") |>
    step_measure_input_long(
      ri_signal,
      location = vars(elution_time),
      col_name = "ri"
    ) |>
    step_sec_baseline() |>
    step_sec_integration_window() |>
    step_sec_conventional_cal(standards = standards, extrapolation = "none") |>
    step_sec_mw_averages(measures = "ri") |>
    prep() |>
    bake(new_data = NULL)
}
batch_1 <- process("PS-50K")
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.
batch_2 <- process("PS-100K")
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.
batch_3 <- process("PS-500K")
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.

# Compare three batches
comparison <- measure_sec_compare(
  batch_1,
  batch_2,
  batch_3,
  samples = c("Batch 1", "Batch 2", "Batch 3")
)

# View summary table
comparison$summary
#> # A tibble: 3 × 5
#>   sample    mw_mn   mw_mw   mw_mz mw_dispersity
#>   <chr>     <dbl>   <dbl>   <dbl>         <dbl>
#> 1 Batch 1  48771.  50260.  51792.          1.03
#> 2 Batch 2  98508. 100539. 102610.          1.02
#> 3 Batch 3 492492. 502537. 512794.          1.02

# View differences from reference
comparison$differences
#> # A tibble: 3 × 9
#>   sample  mw_mn_diff mw_mn_pct mw_mw_diff mw_mw_pct mw_mz_diff mw_mz_pct
#>   <chr>        <dbl>     <dbl>      <dbl>     <dbl>      <dbl>     <dbl>
#> 1 Batch 1         0         0          0         0          0        0  
#> 2 Batch 2     49737.      102      50279       100      50818.      98.1
#> 3 Batch 3    443721.      910.    452277.      900.    461003.     890. 
#> # ℹ 2 more variables: mw_dispersity_diff <dbl>, mw_dispersity_pct <dbl>

# Display overlay plot
comparison$plot


# Compare only MW averages without plot
measure_sec_compare(
  batch_1,
  batch_2,
  metrics = "mw_averages",
  plot = FALSE
)
#> SEC Multi-Sample Comparison
#> ============================================================ 
#> Samples: 2 
#> Reference: batch_1 
#> 
#> Summary:
#> # A tibble: 2 × 5
#>   sample   mw_mn   mw_mw   mw_mz mw_dispersity
#>   <chr>    <dbl>   <dbl>   <dbl>         <dbl>
#> 1 batch_1 48771.  50260.  51792.          1.03
#> 2 batch_2 98508. 100539. 102610.          1.02
#> 
#> Differences from reference:
#> # A tibble: 2 × 9
#>   sample  mw_mn_diff mw_mn_pct mw_mw_diff mw_mw_pct mw_mz_diff mw_mz_pct
#>   <chr>        <dbl>     <dbl>      <dbl>     <dbl>      <dbl>     <dbl>
#> 1 batch_1         0          0          0         0         0        0  
#> 2 batch_2     49737.       102      50279       100     50818.      98.1
#> # ℹ 2 more variables: mw_dispersity_diff <dbl>, mw_dispersity_pct <dbl>
```
