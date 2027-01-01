# Create SEC Results Object

Constructor for the `sec_results` class, which wraps processed SEC/GPC
data and enables ggplot2's
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
functionality for automatic visualization.

## Usage

``` r
sec_results(data, sample_id = NULL)
```

## Arguments

- data:

  A data frame containing processed SEC results with measure columns.
  Typically the output from
  [`bake()`](https://recipes.tidymodels.org/reference/bake.html) on a
  prepped SEC recipe.

- sample_id:

  Optional. Column name containing sample identifiers. If `NULL`,
  auto-detection is attempted.

## Value

An object of class `sec_results` (inherits from `tbl_df`).

## Details

The `sec_results` class provides a unified interface for SEC/GPC data
that enables:

- Automatic plot selection via
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)

- Integration with ggplot2 theming

- Summary statistics access

**Expected Data Structure:** The input data should contain measure
columns (list columns with `location` and `value` components). Common
measure columns include:

- `ri`, `uv`, `mals` - Detector signals

- `mw` - Molecular weight from calibration

- `concentration` - Concentration profile

- `intrinsic_visc` - Intrinsic viscosity

- `rg` - Radius of gyration

## See also

Other sec-visualization:
[`autoplot.sec_results()`](https://jameshwade.github.io/measure.sec/reference/autoplot.sec_results.md),
[`plot_sec()`](https://jameshwade.github.io/measure.sec/reference/plot_sec.md),
[`plot_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_calibration.md),
[`plot_sec_chromatogram()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_chromatogram.md),
[`plot_sec_composition()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_composition.md),
[`plot_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_conformation.md),
[`plot_sec_multidetector()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_multidetector.md),
[`plot_sec_mwd()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_mwd.md)

## Examples

``` r
library(ggplot2)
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

# Wrap as sec_results
results <- sec_results(processed, sample_id = "sample_id")
results
#> 
#> ── SEC Analysis Results ────────────────────────────────────────────────────────
#> • Samples: 2
#> • Measure columns: "ri" and "mw"
#> • Sample ID column: "sample_id"
#> 
#> # A tibble: 2 × 10
#>   sample_id          ri elution_time  .integration_window          mw  mw_mn
#> * <chr>          <meas> <list>        <list>                   <meas>  <dbl>
#> 1 PS-50K    [2,001 × 2] <dbl [2,001]> <tibble [1 × 2]>    [2,001 × 2] 48771.
#> 2 PS-100K   [2,001 × 2] <dbl [2,001]> <tibble [1 × 2]>    [2,001 × 2] 98508.
#> # ℹ 4 more variables: mw_mw <dbl>, mw_mz <dbl>, mw_mp <dbl>,
#> #   mw_dispersity <dbl>

# Use autoplot for automatic visualization
autoplot(results)

autoplot(results, type = "mwd")
```
