# Generate Molecular Weight Distribution Curve

`step_sec_mw_distribution()` creates a *specification* of a recipe step
that generates molecular weight distribution curves from SEC/GPC data.

## Usage

``` r
step_sec_mw_distribution(
  recipe,
  measures = NULL,
  type = c("differential", "cumulative", "both"),
  calibration = NULL,
  n_points = 100L,
  mw_range = NULL,
  normalize = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_mw_distribution"),
  mw_col = NULL,
  mw_scale = NULL,
  integration_range = NULL
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  An optional character vector of measure column names.

- type:

  Type of distribution to generate:

  - `"differential"` (default): dW/d(log M) differential distribution

  - `"cumulative"`: Cumulative weight fraction distribution

  - `"both"`: Generate both distributions

- calibration:

  Calibration method for converting x-axis to log(MW). See
  [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
  for details.

- n_points:

  Number of points in the output distribution. Default is 100. If
  `NULL`, uses the original data resolution. With disjoint retained
  support, the regular grid is augmented with support endpoints.

- mw_range:

  Optional numeric vector `c(min, max)` specifying the MW range for the
  output distribution. If `NULL`, uses the range from data.

- normalize:

  Logical. Should the differential distribution be normalized to
  integrate to 1? Default is `TRUE`.

- role:

  Role for generated columns. Default is `"predictor"`.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- mw_col:

  Optional per-slice molecular-weight measure column. A matching curve
  produced by
  [`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
  is detected automatically.

- mw_scale:

  Scale of `mw_col`: `"log10"` or `"absolute"`. Required for untagged
  curves; see
  [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md).

- integration_range:

  Optional limits on the original elution axis.

## Value

An updated recipe with the new step added.

## Details

This step transforms the raw chromatogram into standard MW distribution
representations:

**Differential Distribution (dW/d(log M)):** The weight fraction per
unit log(MW). This representation is preferred because the area under
the curve represents the weight fraction in that MW range.

**Cumulative Distribution:** The cumulative weight fraction from low to
high MW. Values range from 0 to 1. Weight is integrated on the original
elution axis before transforming to log(MW), so a nonlinear calibration
is handled without treating the signal as a density on the
molecular-weight axis. The selected MW curve must be strictly monotonic
and valid over the integration range. When `mw_range` restricts the
plotted range, it displays a portion of the full distribution; it does
not renormalize that portion to 1. Row-level `.integration_window` and
`.excluded_regions` metadata are honored; an explicit
`integration_range` overrides the row's integration window. Only regions
marked for `integration` or `both` are applied.

When exclusions leave disjoint support, cumulative curves use unique
increasing log(MW) locations and plateau across excluded intervals.
Differential curves include duplicated boundary locations for the
one-sided density jumps and zero density across each excluded interval.
Do not average values at duplicated locations when regularizing a
differential curve.

The selected measure column is replaced by the requested distribution.
With `type = "both"`, two additional columns, `<measure>_differential`
and `<measure>_cumulative`, are added and the selected column is
replaced by the differential curve. Their `location` values are
log10(MW), and their `value` entries are the corresponding distribution
values.

## See also

Other sec-chromatography:
[`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md),
[`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md),
[`step_sec_detector_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_broadening.md),
[`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md),
[`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md),
[`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md),
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md),
[`step_sec_mw_fractions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_fractions.md),
[`step_sec_peaks_deconvolve()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_deconvolve.md),
[`step_sec_peaks_detect()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_detect.md),
[`step_sec_peaks_refine()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_refine.md)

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

# Baseline, integration limits and a molecular weight for each reading
calibrated <- recipe(ri_signal + elution_time ~ sample_id, data = run) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_sec_baseline(measures = "ri") |>
  step_sec_integration_window(measures = "ri") |>
  step_sec_conventional_cal(standards = standards, extrapolation = "none")

result <- calibrated |>
  step_sec_mw_distribution(type = "differential") |>
  prep() |>
  bake(new_data = NULL)
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.

# The location is now log10(MW)
head(result$ri[[1]])
#> # A measure_tbl: 6 x 2
#>   location    value
#>      <dbl>    <dbl>
#> 1     4.67 0       
#> 2     4.67 0.000420
#> 3     4.68 0.00106 
#> 4     4.69 0.000637
#> 5     4.69 0       
#> 6     4.70 0       
```
