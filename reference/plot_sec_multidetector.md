# Plot Multi-Detector SEC Overlay

Creates an overlay plot of multiple SEC detectors, optionally normalized
and aligned.

## Usage

``` r
plot_sec_multidetector(
  data,
  detectors,
  sample_id = NULL,
  samples = NULL,
  normalize = TRUE,
  x_label = "Elution Time (min)",
  facet = FALSE,
  ...
)
```

## Arguments

- data:

  A data frame containing SEC results with multiple detector measure
  columns.

- detectors:

  Character vector of detector column names to include. Common values:
  `c("ri", "uv", "mals", "visc")`.

- sample_id:

  Column name containing sample identifiers. If `NULL`, plots all
  samples or auto-detects.

- samples:

  Character vector of specific sample IDs to plot. If `NULL`, plots all
  samples.

- normalize:

  Logical. Normalize each detector to 0-1 range for comparison? Default
  is `TRUE`.

- x_label:

  Label for x-axis. Default is "Elution Time (min)".

- facet:

  Logical. Create separate panel for each sample? Default is `FALSE`
  (overlay).

- ...:

  Additional arguments passed to
  [`ggplot2::geom_line()`](https://ggplot2.tidyverse.org/reference/geom_path.html).

## Value

A ggplot2 object.

## Details

Multi-detector overlay plots are essential for:

- Verifying detector alignment after delay correction

- Identifying composition drift in copolymers (UV/RI differences)

- Detecting aggregates (MALS response higher than expected from RI)

- Checking for baseline issues across detectors

When `normalize = TRUE` (default), each detector signal is scaled to 0-1
range, making it easy to compare peak shapes and positions across
detectors with very different response magnitudes.

## See also

Other sec-visualization:
[`autoplot.sec_results()`](https://jameshwade.github.io/measure.sec/reference/autoplot.sec_results.md),
[`plot_sec()`](https://jameshwade.github.io/measure.sec/reference/plot_sec.md),
[`plot_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_calibration.md),
[`plot_sec_chromatogram()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_chromatogram.md),
[`plot_sec_composition()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_composition.md),
[`plot_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_conformation.md),
[`plot_sec_mwd()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_mwd.md),
[`sec_results()`](https://jameshwade.github.io/measure.sec/reference/sec_results.md)

## Examples

``` r
library(recipes)
library(measure)

# Two polystyrene samples
runs <- subset(sec_triple_detect, sample_id %in% c("PS-50K", "PS-100K"))

processed <- recipe(
  ri_signal + uv_signal + mals_signal + elution_time ~ sample_id,
  data = runs
) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_measure_input_long(
    uv_signal,
    location = vars(elution_time),
    col_name = "uv"
  ) |>
  step_measure_input_long(
    mals_signal,
    location = vars(elution_time),
    col_name = "mals"
  ) |>
  step_sec_baseline() |>
  prep() |>
  bake(new_data = NULL)

# Multi-detector overlay for single sample
plot_sec_multidetector(
  processed,
  detectors = c("ri", "uv", "mals"),
  sample_id = "sample_id",
  samples = "PS-100K"
)


# Faceted by sample
plot_sec_multidetector(
  processed,
  detectors = c("ri", "uv"),
  sample_id = "sample_id",
  facet = TRUE
)
```
