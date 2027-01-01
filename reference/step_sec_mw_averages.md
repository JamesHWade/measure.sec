# Calculate Molecular Weight Averages for SEC/GPC

`step_sec_mw_averages()` creates a *specification* of a recipe step that
calculates molecular weight averages from size exclusion chromatography
data.

## Usage

``` r
step_sec_mw_averages(
  recipe,
  measures = NULL,
  calibration = NULL,
  integration_range = NULL,
  output_cols = c("mn", "mw", "mz", "mp", "dispersity"),
  include_uncertainty = FALSE,
  calibration_error = NULL,
  prefix = "mw_",
  role = "predictor",
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_mw_averages"),
  mw_col = NULL,
  mw_scale = NULL,
  include_budget = FALSE
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  An optional character vector of measure column names.

- calibration:

  Calibration method for converting x-axis to log(MW). Can be:

  - `NULL` (default): Assumes x-axis is already log10(MW)

  - A numeric vector of length 2: Linear calibration
    `c(slope, intercept)` where `log10(MW) = slope * x + intercept`

  - `"auto"`: Estimate from data range (assumes typical polymer range)

- integration_range:

  Optional numeric vector `c(min, max)` specifying the x-axis range for
  integration. If `NULL`, uses a row-specific `.integration_window` when
  present, otherwise the full measured range.

- output_cols:

  Character vector of metrics to calculate. Default includes all:
  `c("mn", "mw", "mz", "mp", "dispersity")`.

- include_uncertainty:

  Logical. If `TRUE`, adds the standard uncertainty of Mn, Mw, Mz and
  dispersity. Default is `FALSE`.

- calibration_error:

  Standard deviation of one calibration standard in log10(MW) units.
  Optional when the molecular-weight curve comes from
  [`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md),
  which supplies the residual standard error of its fit. Set it to use a
  known value instead, such as the certified uncertainty of the
  standards.

- prefix:

  Prefix for output column names. Default is `"mw_"`.

- role:

  Role for generated columns. Default is `"predictor"`.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- mw_col:

  Optional name of a measure column containing molecular weight at each
  concentration slice. A curve created by
  [`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
  for the selected signal is used automatically when it is unambiguous.
  Do not combine this with `calibration`.

- mw_scale:

  Scale of `mw_col`: `"log10"` or `"absolute"` (g/mol). Required for a
  manually supplied curve; inferred for a tagged calibration curve. When
  no MW curve or calibration is supplied, the signal location is
  interpreted as log10(MW) for backwards compatibility.

- include_budget:

  With `include_uncertainty = TRUE`, keep unrounded standard
  uncertainties and add a prefixed `uncertainty_budget` list column.
  Each absolute-detector budget reports relative Mw contributions and
  whether systematic sensitivities cancel in dispersity. A composite
  source has no single sensitivity. Rows without absolute propagation
  contain NULL.

## Value

An updated recipe with the new step added.

## Details

This step calculates standard molecular weight averages from SEC/GPC
data:

|        |                     |                                   |
|--------|---------------------|-----------------------------------|
| Metric | Formula             | Description                       |
| Mn     | sum(w) / sum(w/M)   | Number-average molecular weight   |
| Mw     | sum(wM) / sum(w)    | Weight-average molecular weight   |
| Mz     | sum(wM^2) / sum(wM) | Z-average molecular weight        |
| Mp     | M at peak maximum   | Peak molecular weight             |
| D      | Mw/Mn               | Dispersity (polydispersity index) |

The detector signal is assumed to be proportional to weight
concentration. For RI detection, this is typically valid. For UV
detection, response factors may need to be applied first. Slice weights
use trapezoidal integration on the original elution axis, including for
unevenly spaced data. When `.excluded_regions` is present, regions
marked `integration` or `both` are removed and each retained interval is
integrated separately; baseline-only exclusions do not affect these
calculations. Explicit `integration_range` values override row-specific
`.integration_window` metadata. A positive signal without a valid
molecular weight is an error, rather than silently discarded.
`calibration = "auto"` generates an illustrative synthetic axis, not an
experimental calibration.

**Checks on the integrated signal:**

The step warns when more than 1% of the area, or 5% of the Mz numerator
`sum(w * M^2)`, comes from outside the elution range of the calibration
standards. It gives a similar warning when no integration range was set
and baseline outside the detected peak contributes that much.

**Uncertainty:**

With `include_uncertainty = TRUE` the step reports standard
uncertainties (one standard deviation) from two sources:

- The calibration fit or absolute detector model. Only an error that
  scales Mn and Mw equally cancels in dispersity. Sensitivities can vary
  by slice.

- White detector noise, estimated from the trace. Smoothing before this
  step makes the estimate too small.

For a 95% interval from a fit with few standards, multiply by
`qt(0.975, df)`, where `df` is the residual degrees of freedom of the
fit.

The estimate leaves out baseline placement, integration limits, band
broadening, flow-rate changes, sample preparation, and any mismatch
between the polymer and the standards. If no calibration fit is
available, `calibration_error` is applied as a shift common to all
slices. Such a shift says nothing about dispersity, so that uncertainty
is `NA`.

**Prerequisites:**

- Data should be baseline corrected

- X-axis should represent retention time/volume or log(MW)

- Integration limits should exclude solvent peaks

## See also

Other sec-chromatography:
[`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md),
[`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md),
[`step_sec_detector_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_broadening.md),
[`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md),
[`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md),
[`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md),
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

calibrated |>
  step_sec_mw_averages() |>
  prep() |>
  bake(new_data = NULL) |>
  dplyr::select(sample_id, dplyr::starts_with("mw_"))
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.
#> # A tibble: 1 × 6
#>   sample_id  mw_mn   mw_mw   mw_mz  mw_mp mw_dispersity
#>   <chr>      <dbl>   <dbl>   <dbl>  <dbl>         <dbl>
#> 1 PS-100K   98508. 100539. 102610. 99543.          1.02

# With standard uncertainties from the calibration fit and detector noise
calibrated |>
  step_sec_mw_averages(
    include_uncertainty = TRUE,
    calibration_error = 0.02 # RMSE in log10(MW)
  ) |>
  prep() |>
  bake(new_data = NULL) |>
  dplyr::select(sample_id, dplyr::starts_with("mw_"))
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.
#> # A tibble: 1 × 10
#>   sample_id  mw_mn   mw_mw   mw_mz  mw_mp mw_dispersity mw_mn_uncertainty
#>   <chr>      <dbl>   <dbl>   <dbl>  <dbl>         <dbl>             <dbl>
#> 1 PS-100K   98508. 100539. 102610. 99543.          1.02              1900
#> # ℹ 3 more variables: mw_mw_uncertainty <dbl>, mw_mz_uncertainty <dbl>,
#> #   mw_dispersity_uncertainty <dbl>
```
