# Normalize Multi-Angle Light Scattering Detectors with an Isotropic Standard

Computes per-angle photodiode normalization factors from an injection of
an isotropic scatterer (\\R_g \< 10\text{ nm}\\, such as toluene, BSA
monomer, or low-MW narrow polystyrene/PEG) relative to a reference angle
(typically \\90^\circ\\).

## Usage

``` r
measure_sec_mals_normalize(
  data,
  mals_cols,
  angles,
  reference_angle = 90,
  window = NULL
)
```

## Arguments

- data:

  One-row data frame containing baseline-corrected, delay-aligned light
  scattering measure columns.

- mals_cols:

  Character vector of light scattering measure column names (at least 2
  angles).

- angles:

  Numeric vector of detection angles in degrees matching `mals_cols`.

- reference_angle:

  Reference detection angle in degrees (default `90`). Must be present
  in `angles`.

- window:

  Optional length-2 numeric elution window `c(start, end)` enclosing the
  isotropic standard peak. Auto-detected from the reference angle when
  `NULL`.

## Value

An object of class `sec_mals_normalization` with:

- `factors`: named numeric vector of multiplicative normalization
  factors (`factors[ref] == 1`) scaling each angle onto the reference
  detector's calibrated Rayleigh-ratio scale.

- `angles`: named numeric vector of angles.

- `reference_angle`: scalar reference angle.

- `summary`: tibble with `column`, `angle`, `area`, `factor`, and
  `shape_misfit` (RMS peak-shape difference after normalization).

## See also

[`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md),
[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md)

Other sec-calibration:
[`load_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/load_sec_calibration.md),
[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md),
[`save_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/save_sec_calibration.md),
[`sec_calibration_standards`](https://jameshwade.github.io/measure.sec/reference/sec_calibration_standards.md),
[`sec_pmma_standards`](https://jameshwade.github.io/measure.sec/reference/sec_pmma_standards.md),
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md),
[`step_sec_broad_standard()`](https://jameshwade.github.io/measure.sec/reference/step_sec_broad_standard.md),
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md),
[`step_sec_universal_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_universal_cal.md)
