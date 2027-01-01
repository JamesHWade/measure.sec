# Load SEC Calibration Parameters

Loads previously saved SEC calibration parameters for use in
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md).
This enables reusing established calibrations without refitting.

## Usage

``` r
load_sec_calibration(file)
```

## Arguments

- file:

  Path to the calibration file (`.rds` or `.yaml`/`.yml`).

## Value

A `sec_calibration` object that can be passed to the `calibration`
argument of
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md).

## Details

The loaded calibration can be used in two ways:

1.  **Direct use**: Pass to
    `step_sec_conventional_cal(calibration = cal)` to skip fitting and
    use the pre-established calibration. To treat the new samples
    differently, pass `extrapolation`, `output_col` or `log_output` too.
    Otherwise the saved values apply.

2.  **Inspection**: Use [`print()`](https://rdrr.io/r/base/print.html)
    or [`summary()`](https://rdrr.io/r/base/summary.html) to view
    calibration details.

## See also

[`save_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/save_sec_calibration.md),
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)

Other sec-calibration:
[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md),
[`measure_sec_mals_normalize()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_mals_normalize.md),
[`save_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/save_sec_calibration.md),
[`sec_calibration_standards`](https://jameshwade.github.io/measure.sec/reference/sec_calibration_standards.md),
[`sec_pmma_standards`](https://jameshwade.github.io/measure.sec/reference/sec_pmma_standards.md),
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md),
[`step_sec_broad_standard()`](https://jameshwade.github.io/measure.sec/reference/step_sec_broad_standard.md),
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md),
[`step_sec_universal_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_universal_cal.md)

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

rec <- recipe(ri_signal + elution_time ~ sample_id, data = run) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_sec_baseline()

# Fit the calibration and save it
file <- tempfile(fileext = ".rds")
rec |>
  step_sec_conventional_cal(standards = standards, extrapolation = "none") |>
  prep() |>
  save_sec_calibration(file)
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.
#> ✔ Saved cubic calibration to /tmp/RtmpSaYa4m/file23d7149608d4.rds

# Load a saved calibration
cal <- load_sec_calibration(file)
#> ℹ Loaded cubic calibration (R² = 0.9995)
print(cal)
#> 
#> ── SEC Calibration ─────────────────────────────────────────────────────────────
#> Fit type: cubic (degree 3)
#> Calibration range: 11.15 to 20.79
#> Standards: 16
#> 
#> ── Fit Quality ──
#> 
#> R²: 0.999466
#> RMSE (log MW): 0.0294
#> Max % deviation: 14.43%
#> 
#> ── Settings ──
#> 
#> Extrapolation: none
#> Output column: mw
#> Log output: TRUE
#> 
#> ── Metadata ──
#> 
#> Created: 2027-01-01 15:41:21
#> measure.sec version: 0.0.0.9000

# Use in a recipe (no fitting needed)
rec |>
  step_sec_conventional_cal(calibration = cal) |>
  prep() |>
  bake(new_data = NULL)
#> ℹ Using pre-loaded cubic calibration (R² = 0.9995)
#> # A tibble: 1 × 4
#>   sample_id          ri elution_time           mw
#>   <chr>          <meas> <list>             <meas>
#> 1 PS-100K   [2,001 × 2] <dbl [2,001]> [2,001 × 2]
```
