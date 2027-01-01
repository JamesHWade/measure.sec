# Conventional Calibration for SEC Using Narrow Standards

`step_sec_conventional_cal()` creates a *specification* of a recipe step
that fits a calibration curve from narrow molecular weight standards and
applies it to convert elution time/volume to molecular weight.

## Usage

``` r
step_sec_conventional_cal(
  recipe,
  measures = NULL,
  standards = NULL,
  calibration = NULL,
  fit_type = c("cubic", "quadratic", "linear", "fifth", "gam"),
  extrapolation = c("warn", "none", "linear"),
  output_col = "mw",
  log_output = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_conventional_cal")
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of measure columns to apply calibration to. If
  `NULL`, uses all measure columns.

- standards:

  A data frame containing calibration standards with columns:

  - `location` (or `time`, `volume`, `retention`): Elution position

  - `log_mw` (or `mw`): Molecular weight (will be log-transformed if
    `mw`) Required unless `calibration` is provided.

- calibration:

  A calibration object from
  [`load_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/load_sec_calibration.md).
  The step then uses the saved curve and fits nothing. See *Reusing a
  saved calibration*.

- fit_type:

  Type of fit for the calibration curve:

  - `"cubic"` (default): Third-order polynomial

  - `"quadratic"`: Second-order polynomial

  - `"linear"`: First-order (linear) fit

  - `"fifth"`: Fifth-order polynomial

  - `"gam"`: Generalized Additive Model with cubic splines (requires
    mgcv)

- extrapolation:

  How to handle data outside the calibration range:

  - `"warn"` (default): Extrapolate but warn

  - `"none"`: Return NA for out-of-range values

  - `"linear"`: Use linear extrapolation at boundaries

- output_col:

  Name for the output molecular weight column. Default is `"mw"`. The
  step stops with an error if the data already have a column with this
  name.

- log_output:

  Logical. If `TRUE` (default), output column contains log10(MW). If
  `FALSE`, output contains MW in Daltons.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

## Value

An updated recipe with the new step added.

## Details

This step performs conventional (also called relative) SEC calibration
using narrow dispersity standards of known molecular weight. The
calibration curve relates elution position to log(MW):

\$\$\log\_{10}(M) = f(V_e)\$\$

where f is a polynomial function and V_e is the elution volume or time.

**Calibration Curve Fitting:**

The calibration is fit using orthogonal polynomials for numerical
stability. At least 2 standards are required for linear fits, 3 for
quadratic fits, and 4 for cubic fits. Additional standards are needed to
estimate residual variation.

**Important Considerations:**

- Standards should bracket the MW range of interest

- Calibration is polymer-specific (different polymers have different
  hydrodynamic volumes at the same MW)

- For cross-polymer comparisons, use universal calibration instead
  ([`step_sec_universal_cal`](https://jameshwade.github.io/measure.sec/reference/step_sec_universal_cal.md))

**Fit Quality Metrics:** The
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) method
returns calibration coefficients and R-squared values for assessing fit
quality. R² \> 0.999 is typical for good calibrations.

## Reusing a saved calibration

With `calibration`, the curve, its range and its standards come from the
saved calibration.

`extrapolation`, `output_col` and `log_output` describe what to do with
the new samples. A value in the call is used. Without one, the step uses
the value that was saved.

`fit_type` and `standards` describe the curve, which is not fitted
again. Leave them out. The step stops with an error if either one
disagrees with the saved calibration.

## See also

Other sec-calibration:
[`load_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/load_sec_calibration.md),
[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md),
[`measure_sec_mals_normalize()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_mals_normalize.md),
[`save_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/save_sec_calibration.md),
[`sec_calibration_standards`](https://jameshwade.github.io/measure.sec/reference/sec_calibration_standards.md),
[`sec_pmma_standards`](https://jameshwade.github.io/measure.sec/reference/sec_pmma_standards.md),
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md),
[`step_sec_broad_standard()`](https://jameshwade.github.io/measure.sec/reference/step_sec_broad_standard.md),
[`step_sec_universal_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_universal_cal.md)

## Examples

``` r
library(recipes)
library(measure)

# One polystyrene sample
run <- subset(sec_triple_detect, sample_id == "PS-100K")

# Create calibration standards data
standards <- data.frame(
  retention = sec_ps_standards$retention_time,
  log_mw = sec_ps_standards$log_mp
)

# Apply conventional calibration
rec <- recipe(ri_signal + elution_time ~ sample_id, data = run) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_sec_baseline() |>
  step_sec_integration_window() |>
  step_sec_conventional_cal(
    standards = standards,
    fit_type = "cubic",
    extrapolation = "none"
  ) |>
  prep()
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.

# Check calibration quality
quality <- tidy(rec, number = 4)
quality[c("r_squared", "rmse_log_mw")]
#> # A tibble: 1 × 2
#>   r_squared rmse_log_mw
#>       <dbl>       <dbl>
#> 1     0.999      0.0294

# log10(MW) at the top of the peak. The sample is 100,000 g/mol
result <- bake(rec, new_data = NULL)
result$mw[[1]][which.max(result$ri[[1]]$value), ]
#> # A measure_tbl: 1 x 2
#>   location value
#>      <dbl> <dbl>
#> 1     14.5  5.00
```
