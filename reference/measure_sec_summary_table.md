# Generate SEC Summary Table

Creates a summary table of SEC analysis results with key metrics for
each sample.

## Usage

``` r
measure_sec_summary_table(
  data,
  mw_col = NULL,
  include_mw = TRUE,
  include_fractions = TRUE,
  include_purity = TRUE,
  sample_id = NULL,
  additional_cols = NULL,
  digits = 2
)
```

## Arguments

- data:

  A data frame containing SEC results.

- mw_col:

  Column name containing molecular weight averages (list column with Mn,
  Mw, Mz, dispersity).

- include_mw:

  Logical. Include molecular weight averages? Default is `TRUE`.

- include_fractions:

  Logical. Include MW fractions if available? Default is `TRUE`.

- include_purity:

  Logical. Include purity metrics (HMWS, monomer, LMWS) if available?
  Default is `TRUE`.

- sample_id:

  Column name for sample identifiers.

- additional_cols:

  Character vector of additional columns to include in the summary.

- digits:

  Number of decimal places for numeric columns. Default is 2.

## Value

A tibble with one row per sample containing:

- sample_id:

  Sample identifier

- Mn:

  Number-average molecular weight

- Mw:

  Weight-average molecular weight

- Mz:

  Z-average molecular weight

- dispersity:

  Polydispersity index (Mw/Mn)

- purity_hmws:

  Percent high MW species (if available)

- purity_monomer:

  Percent monomer (if available)

- purity_lmws:

  Percent low MW species (if available)

## Details

This function creates a publication-ready summary table of SEC results.
It automatically detects and includes available metrics.

**Typical Summary Metrics:**

- Molecular weight averages: Mn, Mw, Mz

- Dispersity (PDI): Mw/Mn

- Purity metrics: %HMWS, %Monomer, %LMWS

- MW fractions: % above/below cutoffs

- Recovery: % mass balance

## See also

Other sec-export:
[`measure_sec_compare()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_compare.md),
[`measure_sec_report()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_report.md),
[`measure_sec_slice_table()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_slice_table.md)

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

# Generate summary after SEC processing
summary_tbl <- measure_sec_summary_table(
  processed,
  sample_id = "sample_id"
)

# Print formatted table
print(summary_tbl)
#> SEC Analysis Summary
#> ============================================================ 
#> Samples: 2 
#> 
#> # A tibble: 2 × 5
#>   sample_id  mw_mn   mw_mw   mw_mz mw_dispersity
#>   <chr>      <dbl>   <dbl>   <dbl>         <dbl>
#> 1 PS-50K    48771.  50260.  51792.          1.03
#> 2 PS-100K   98508. 100539. 102610.          1.02

# Export to CSV
file <- tempfile(fileext = ".csv")
write.csv(summary_tbl, file, row.names = FALSE)
```
