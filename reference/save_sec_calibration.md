# Save SEC Calibration Parameters

Extracts calibration parameters from a prepped recipe and saves them to
a file for later reuse. This allows calibrations to be established once
and applied to future analyses without re-fitting.

## Usage

``` r
save_sec_calibration(
  prepped_recipe,
  file,
  step_number = NULL,
  metadata = NULL,
  overwrite = FALSE
)
```

## Arguments

- prepped_recipe:

  A prepped recipe containing a trained calibration step (e.g.,
  `step_sec_conventional_cal`).

- file:

  Path to save the calibration file. File extension determines format:
  `.rds` for RDS format (default), `.yaml` or `.yml` for YAML format.

- step_number:

  Integer. Which step to extract calibration from. If NULL (default),
  finds the first calibration step automatically.

- metadata:

  Optional named list of additional metadata to include (e.g.,
  `instrument`, `column`, `analyst`, `date`).

- overwrite:

  Logical. If TRUE, overwrite existing file. Default FALSE.

## Value

Invisibly returns the calibration object that was saved.

## Details

The saved calibration includes:

- Calibration fit coefficients and polynomial degree

- Calibration range (valid elution range)

- Fit diagnostics (R², RMSE, per-standard results)

- Original standards data

- Settings (fit_type, extrapolation, log_output)

- Timestamp and version information

- Optional user-provided metadata

RDS format preserves all R objects exactly and is recommended for most
uses. YAML format is human-readable and useful for documentation or
version control. It stores polynomial coefficients, so a `"gam"`
calibration can only be saved as RDS.

## See also

[`load_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/load_sec_calibration.md),
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)

Other sec-calibration:
[`load_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/load_sec_calibration.md),
[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md),
[`measure_sec_mals_normalize()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_mals_normalize.md),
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
  save_sec_calibration(
    file,
    metadata = list(
      column = "PLgel 5um Mixed-C",
      instrument = "Agilent 1260",
      analyst = "JW"
    )
  )
#> Warning: Standard at 12.58 has 14.4% MW deviation.
#> ℹ Consider removing outlier standards or using a different fit type.
#> ✔ Saved cubic calibration to /tmp/RtmpFRAhsx/file223a5fe414e2.rds
```
