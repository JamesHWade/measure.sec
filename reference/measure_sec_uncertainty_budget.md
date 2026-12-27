# Plan an Approximate Uncertainty Budget for Light-Scattering SEC Molar Mass

This planning approximation assumes constant sensitivities and common
multiplicative calibration errors. For a fitted trace with
slice-dependent sensitivities and measured noise use
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
with `include_budget = TRUE` and `include_uncertainty = TRUE`.

## Usage

``` r
measure_sec_uncertainty_budget(
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = 0,
  injection_mass_rel_error = 0,
  random_mw_rel_error = 0,
  dn_dc_in_concentration = FALSE
)
```

## Arguments

- dn_dc_rel_error:

  Relative standard uncertainty of `dn/dc` (e.g. `0.02` for 2%). Default
  is `0`.

- calibration_constant_rel_error:

  Relative standard uncertainty of the scattering calibration constant.
  Default is `0`.

- injection_mass_rel_error:

  Relative standard uncertainty of injected mass (when concentration
  relies on injected mass). Default is `0`.

- random_mw_rel_error:

  Relative standard uncertainty of \\M_w\\ from detector noise and slice
  angular fits. Default is `0`.

- dn_dc_in_concentration:

  Logical. `TRUE` if concentration comes from a calibrated RI detector
  sharing the same `dn/dc` (sensitivity = 1); `FALSE` if concentration
  is independent of `dn/dc`, e.g., UV or injected-mass normalization
  (sensitivity = 2).

## Value

A tibble of class `sec_uncertainty_budget` with one row per source plus
a `"combined"` summary row, giving `source`, `relative_input_sd`,
`sensitivity`, `relative_mw_contribution`, `variance_share_pct`, and
`cancels_in_dispersity`.

## Details

Summarizes the relative contributions of `dn/dc` uncertainty (accounting
for whether concentration shares `dn/dc`), detector calibration constant
uncertainty, injected-mass uncertainty, and detector/angular random
noise to the combined standard uncertainty of \\M_w\\.

## See also

[`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md),
[`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md),
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)

Other sec-qc:
[`measure_sec_asymmetry()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_asymmetry.md),
[`measure_sec_column_performance()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_column_performance.md),
[`measure_sec_plate_count()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_plate_count.md),
[`measure_sec_recovery()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_recovery.md),
[`measure_sec_resolution()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_resolution.md),
[`measure_sec_suitability()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_suitability.md)
