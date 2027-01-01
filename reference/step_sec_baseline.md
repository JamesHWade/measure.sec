# SEC/GPC Baseline Correction

`step_sec_baseline()` creates a *specification* of a recipe step that
applies baseline correction optimized for Gel Permeation Chromatography
(GPC) or Size Exclusion Chromatography (SEC) data. This method estimates
the baseline by interpolating between baseline regions at the start and
end of the chromatogram.

## Usage

``` r
step_sec_baseline(
  recipe,
  measures = NULL,
  left_frac = 0.05,
  right_frac = 0.05,
  method = "linear",
  rf_span = 2/3,
  rf_maxit = c(20, 20),
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_baseline")
)
```

## Arguments

- recipe:

  A recipe object. The step will be added to the sequence of operations
  for this recipe.

- measures:

  An optional character vector of measure column names to process. If
  `NULL` (the default), all measure columns (columns with class
  `measure_list`) will be processed.

- left_frac:

  Fraction of points from the beginning to use as the left baseline
  region. Default is `0.05` (first 5% of data points). Not used for
  `method = "rf"`.

- right_frac:

  Fraction of points from the end to use as the right baseline region.
  Default is `0.05` (last 5% of data points). Not used for
  `method = "rf"`.

- method:

  Method for baseline estimation. One of:

  - `"linear"` (default): Linear interpolation between left and right
    means

  - `"median"`: Uses median of baseline regions (more robust to
    outliers)

  - `"spline"`: Smooth spline through baseline regions

  - `"rf"`: Robust local regression (IDPmisc::rfbaseline) for curved or
    drifting baselines. Does not use left_frac/right_frac.

- rf_span:

  Span parameter for RF baseline (only used when `method = "rf"`). A
  numeric value between 0 and 1 specifying the fraction of points used
  for local regression. Default is `2/3`. Higher values produce smoother
  baselines.

- rf_maxit:

  Maximum iterations for RF baseline (only used when `method = "rf"`). A
  numeric vector of length 2 specifying max iterations for the two
  stages of the robust fitting. Default is `c(20, 20)`.

- role:

  Not used by this step since no new variables are created.

- trained:

  A logical to indicate if the quantities for preprocessing have been
  estimated.

- skip:

  A logical. Should the step be skipped when the recipe is baked?

- id:

  A character string that is unique to this step to identify it.

## Value

An updated version of `recipe` with the new step added to the sequence
of any existing operations.

## Details

When the beginning and end of a chromatogram contain baseline-only
observations, this step estimates a baseline by:

1.  Identifying baseline regions at the start and end of the
    chromatogram

2.  Computing a representative baseline value for each region (mean or
    median)

3.  Interpolating between these values to estimate the full baseline

4.  Subtracting the estimated baseline from the signal

The `left_frac` and `right_frac` parameters control how much of the
chromatogram is considered "baseline". Choose values that:

- Include only the flat, signal-free regions

- Exclude any polymer peaks or system peaks

- Are large enough to average out noise

Inspect the selected edge regions before subtraction. A peak that
extends into either region can contribute to the estimated baseline and
lose part of its response during subtraction.

Regions marked `baseline` or `both` by an earlier
[`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md)
are left out of the fit. The edge regions are then the outermost points
that remain, and the fitted baseline is still subtracted from the whole
trace. Beyond the last retained point, `"linear"`, `"median"`, and
`"spline"` extend the fitted line and `"rf"` holds the last fitted
value.

For `"linear"`, `"median"`, and `"spline"`, each selected edge region
must contain at least one finite signal value. Otherwise, correction
stops with an error identifying the unsupported edge, column, and curve.
Only finite values contribute to edge summaries. Linear interpolation
pairs each edge mean with the mean of its supported point indices; the
median method pairs each edge median with the median of those indices.
Spline fitting uses finite edge values at their original indices and
requires four distinct supported indices; fewer indices or a failed fit
produce a warning and use the linear method. Correction retains all
point positions and preserves `NA`, `NaN`, `Inf`, and `-Inf` signal
values. These support requirements do not apply to `"rf"`. For every
method, curves with fewer than 10 points and curves with only missing
values (`NA` or `NaN`) return unchanged with a warning.

Baseline subtraction retains a recorded `g/mL` or `mg/mL` unit on the
current input column. Untagged inputs remain untagged, and invalid
recorded units are rejected. The unit tag describes the values' units;
it does not qualify the selected baseline regions or establish recovery.

**No selectors should be supplied to this step function**. The data
should be in the internal format produced by
[`measure::step_measure_input_wide()`](https://jameshwade.github.io/measure/reference/step_measure_input_wide.html)
or
[`measure::step_measure_input_long()`](https://jameshwade.github.io/measure/reference/step_measure_input_long.html).

## Tidying

When you
[`tidy()`](https://recipes.tidymodels.org/reference/tidy.recipe.html)
this step, a tibble with columns `terms`, `left_frac`, `right_frac`,
`method`, and `id` is returned.

## See also

[`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md)
to leave regions out of the fit,
[`measure::step_measure_baseline_als()`](https://jameshwade.github.io/measure/reference/step_measure_baseline_als.html)
for general-purpose baseline correction,
[`measure::step_measure_detrend()`](https://jameshwade.github.io/measure/reference/step_measure_detrend.html)
for simple trend removal.

Other sec-chromatography:
[`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md),
[`step_sec_detector_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_broadening.md),
[`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md),
[`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md),
[`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md),
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md),
[`step_sec_mw_distribution()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_distribution.md),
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

rec <- recipe(ri_signal + elution_time ~ sample_id, data = run) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  )

# Default settings
rec |>
  step_sec_baseline() |>
  prep() |>
  bake(new_data = NULL)
#> # A tibble: 1 × 3
#>   sample_id          ri elution_time 
#>   <chr>          <meas> <list>       
#> 1 PS-100K   [2,001 × 2] <dbl [2,001]>

# Medians, which outliers affect less
rec |>
  step_sec_baseline(left_frac = 0.1, right_frac = 0.1, method = "median") |>
  prep() |>
  bake(new_data = NULL)
#> # A tibble: 1 × 3
#>   sample_id          ri elution_time 
#>   <chr>          <meas> <list>       
#> 1 PS-100K   [2,001 × 2] <dbl [2,001]>

# Robust fitting, for a curved baseline
if (requireNamespace("IDPmisc", quietly = TRUE)) {
  rec |>
    step_sec_baseline(method = "rf", rf_span = 0.5) |>
    prep() |>
    bake(new_data = NULL)
}
#> # A tibble: 1 × 3
#>   sample_id          ri elution_time 
#>   <chr>          <meas> <list>       
#> 1 PS-100K   [2,001 × 2] <dbl [2,001]>
```
