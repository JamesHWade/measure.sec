# Automatic Plot for SEC Results

Creates a ggplot2 visualization appropriate for SEC/GPC analysis
results. Automatically selects the best plot type based on available
data, or allows explicit selection via the `type` argument.

## Usage

``` r
# S3 method for class 'sec_results'
autoplot(
  object,
  type = c("auto", "chromatogram", "mwd", "conformation", "composition"),
  overlay_mw = TRUE,
  detectors = c("ri", "uv", "mals"),
  log_scale = c("x", "none", "y", "both"),
  ...
)
```

## Arguments

- object:

  An `sec_results` object created by
  [`sec_results()`](https://jameshwade.github.io/measure.sec/reference/sec_results.md).

- type:

  Type of plot to create. One of:

  - `"auto"`: Automatically detect best plot type (default)

  - `"chromatogram"`: Basic chromatogram (signal vs time)

  - `"mwd"`: Molecular weight distribution

  - `"conformation"`: Rg-MW or eta-MW scaling plot

  - `"composition"`: UV/RI ratio or composition plot

- overlay_mw:

  Logical. For chromatogram plots, overlay molecular weight on secondary
  y-axis? Default is `TRUE` when MW data is available.

- detectors:

  Character vector of detector columns to plot for multi-detector
  overlays. Default is `c("ri", "uv", "mals")`.

- log_scale:

  Character. Apply log scale to axes. Options:

  - `"x"`: Log scale on x-axis (default for MWD plots)

  - `"y"`: Log scale on y-axis

  - `"both"`: Log scale on both axes

  - `"none"`: No log scaling

- ...:

  Additional arguments passed to the underlying plot function.

## Value

A ggplot2 object.

## Details

When `type = "auto"` (default), the plot type is selected based on
available data:

1.  If `mw` column present: MWD plot

2.  If multiple detectors: Multi-detector overlay

3.  Otherwise: Basic chromatogram

The resulting ggplot2 object can be further customized with standard
ggplot2 functions like `+ theme_bw()` or `+ labs()`.

## See also

Other sec-visualization:
[`plot_sec()`](https://jameshwade.github.io/measure.sec/reference/plot_sec.md),
[`plot_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_calibration.md),
[`plot_sec_chromatogram()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_chromatogram.md),
[`plot_sec_composition()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_composition.md),
[`plot_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_conformation.md),
[`plot_sec_multidetector()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_multidetector.md),
[`plot_sec_mwd()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_mwd.md),
[`sec_results()`](https://jameshwade.github.io/measure.sec/reference/sec_results.md)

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

# Create sec_results object
results <- sec_results(processed)

# Auto-detect best plot type
autoplot(results)


# Specific plot types
autoplot(results, type = "chromatogram", normalize = TRUE)

autoplot(results, type = "mwd", show_averages = TRUE)


# Customize with ggplot2
autoplot(results, type = "mwd") +
  theme_classic() +
  labs(title = "Molecular Weight Distribution")
```
