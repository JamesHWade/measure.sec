# SEC/GPC Integration Window

`step_sec_integration_window()` creates a *specification* of a recipe
step that defines the integration window (start and end x-axis bounds)
for molecular weight calculations. This step adds an
`.integration_window` column that downstream steps like
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
can use.

## Usage

``` r
step_sec_integration_window(
  recipe,
  measures = NULL,
  start = NULL,
  end = NULL,
  auto_detect = TRUE,
  signal_threshold = 0.002,
  extend_beyond_cal = 0.5,
  calibration_range = NULL,
  min_window_width = 1,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_integration_window"),
  scope = c("sample", "training")
)
```

## Arguments

- recipe:

  A recipe object. The step will be added to the sequence of operations
  for this recipe.

- measures:

  An optional character vector of measure column names to process. If
  `NULL` (the default), all measure columns are used except
  molecular-weight curves from a calibration or light-scattering step.

- start:

  Numeric. Start of integration window (x-axis value, e.g., mL). If
  `NULL` and `auto_detect = TRUE`, determined automatically from data.

- end:

  Numeric. End of integration window (x-axis value, e.g., mL). If `NULL`
  and `auto_detect = TRUE`, determined automatically from data.

- auto_detect:

  Logical. If `TRUE` (default), automatically determine window bounds
  from the data when `start` or `end` is `NULL`.

- signal_threshold:

  Numeric between 0 and 1. When auto-detecting, the smallest local mean
  signal that counts as eluting material, as a fraction of the largest
  local mean. Default is `0.002`. In a noisy trace the limit rises to
  three standard errors of the local mean, whichever is larger.

- extend_beyond_cal:

  Numeric. Fraction of calibration range to extend beyond the maximum
  calibration point for capturing low MW species. Default is `0.5` (50%
  extension). Only used when calibration info is available via
  `calibration_range`.

- calibration_range:

  Optional numeric vector `c(min, max)` specifying the calibration range
  in x-axis units. When provided, auto-detection respects these bounds
  and applies `extend_beyond_cal`.

- min_window_width:

  Numeric. Minimum window width to ensure valid integration. Default is
  `1.0` (1 mL for SEC).

- role:

  Not used by this step since no new variables are created.

- trained:

  A logical to indicate if the quantities for preprocessing have been
  estimated.

- skip:

  A logical. Should the step be skipped when the recipe is baked?

- id:

  A character string that is unique to this step to identify it.

- scope:

  Whether auto-detection runs on each `"sample"` (the default) or finds
  one window for all `"training"` samples together. A training window is
  fixed at
  [`prep()`](https://recipes.tidymodels.org/reference/prep.html) and can
  cut off a new sample that elutes elsewhere.

## Value

An updated version of `recipe` with the new step added to the sequence
of any existing operations. An `.integration_window` column will be
added containing a tibble with `start` and `end` for each sample.

## Details

The integration window defines the x-axis region used for molecular
weight calculations. For SEC/GPC, this typically corresponds to elution
volume.

**Auto-detection algorithm:**

1.  Estimate detector noise from the point-to-point scatter and from how
    far the smoothed trace falls below zero. The second allows for
    detectors that filter their output, whose neighbouring readings move
    together

2.  Find runs where the local mean exceeds `signal_threshold` and the
    noise

3.  Keep each run with at least 2% of the largest run's area, so that a
    separated second population is included and baseline spikes are not

4.  Take the span from the first kept run to the last and extend each
    side by 3% of its width

5.  If `calibration_range` is provided, constrain the start to the
    calibration minimum and allow `extend_beyond_cal` beyond the maximum

6.  Ensure the minimum window width

Correct the baseline first. An offset looks like signal and pushes the
window to the ends of the trace, which gives a warning. A solvent or
system peak also counts as a population. Mark it with
[`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md)
before this step, or set `end` before it. Detection skips regions
excluded from integration.

Detection limits cut the ends of a broad distribution. In simulated
traces with 1% noise, Mz was about 5% low at a dispersity of 4, while Mn
and Mw stayed within 1%.

Real detectors filter their signal, which costs more. With noise
modelled on measured fluorescence, RI, UV and FID baselines at 1% of
peak height, Mz was 4% to 8% low at a dispersity of 2, and Mn and Mw
were typically within 1% to 2%.

**Output format:** The `.integration_window` column contains a list of
tibbles, one per row, each with columns:

- `start`: Start of integration window

- `end`: End of integration window

## Tidying

When you
[`tidy()`](https://recipes.tidymodels.org/reference/tidy.recipe.html)
this step, a tibble with columns `terms`, `start`, `end`, `auto_detect`,
and `id` is returned.

## See also

[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
which uses the integration window,
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
for calibration.

Other sec-chromatography:
[`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md),
[`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md),
[`step_sec_detector_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_broadening.md),
[`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md),
[`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md),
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
  ) |>
  step_sec_baseline()

# Auto-detect integration window
result <- rec |>
  step_sec_integration_window() |>
  prep() |>
  bake(new_data = NULL)
result$.integration_window[[1]]
#> # A tibble: 1 × 2
#>   start   end
#>   <dbl> <dbl>
#> 1  13.8  15.2

# Explicit window bounds
result <- rec |>
  step_sec_integration_window(start = 14, end = 17) |>
  prep() |>
  bake(new_data = NULL)
#> ℹ Both `start` and `end` provided.
#> ℹ `auto_detect` will be ignored.
result$.integration_window[[1]]
#> # A tibble: 1 × 2
#>   start   end
#>   <dbl> <dbl>
#> 1    14    17

# With calibration constraints
result <- rec |>
  step_sec_integration_window(
    calibration_range = c(14.5, 20),
    extend_beyond_cal = 0.5
  ) |>
  prep() |>
  bake(new_data = NULL)
result$.integration_window[[1]]
#> # A tibble: 1 × 2
#>   start   end
#>   <dbl> <dbl>
#> 1  14.4  15.4
```
