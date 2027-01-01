# Quick SEC Plot

Creates an automatic plot appropriate for SEC analysis results.
Dispatches to the most appropriate plot type based on available data.

## Usage

``` r
plot_sec(
  data,
  type = c("auto", "chromatogram", "mwd", "multidetector", "conformation"),
  ...
)
```

## Arguments

- data:

  A data frame containing SEC results with measure columns.

- type:

  Type of plot to create. One of:

  - `"auto"`: Automatically detect (default)

  - `"chromatogram"`: Basic chromatogram

  - `"mwd"`: Molecular weight distribution

  - `"multidetector"`: Multi-detector overlay

  - `"conformation"`: Rg-MW or eta-MW plot

- ...:

  Additional arguments passed to the underlying plot function.

## Value

A ggplot2 object.

## Details

When `type = "auto"` (default), the function chooses the plot type based
on available data:

- If MW column present: MWD plot

- If multiple detectors: Multi-detector overlay

- Otherwise: Basic chromatogram

This is a convenience wrapper that dispatches to the specific plot
functions:
[`plot_sec_chromatogram()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_chromatogram.md),
[`plot_sec_mwd()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_mwd.md),
[`plot_sec_multidetector()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_multidetector.md),
or
[`plot_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_conformation.md).

## See also

Other sec-visualization:
[`autoplot.sec_results()`](https://jameshwade.github.io/measure.sec/reference/autoplot.sec_results.md),
[`plot_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_calibration.md),
[`plot_sec_chromatogram()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_chromatogram.md),
[`plot_sec_composition()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_composition.md),
[`plot_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_conformation.md),
[`plot_sec_multidetector()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_multidetector.md),
[`plot_sec_mwd()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_mwd.md),
[`sec_results()`](https://jameshwade.github.io/measure.sec/reference/sec_results.md)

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

# Auto-detect plot type
plot_sec(processed, sample_id = "sample_id")


# Specific plot type
plot_sec(processed, type = "mwd", sample_id = "sample_id")
```
