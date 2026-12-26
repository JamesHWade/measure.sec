# Calibrate SEC detectors with a narrow standard

Derives what triple detection needs to know about an instrument from one
injection of a well-characterized narrow standard: the response constant
of each detector, the volume between detectors, and how much more one
detector broadens a peak than another.

## Usage

``` r
measure_sec_detector_calibration(
  data,
  ri_col = "ri",
  scattering_cols = c(rals = "rals"),
  visc_col = NULL,
  injection_mass,
  mw,
  dn_dc,
  intrinsic_visc = NULL,
  dispersity = 1,
  log_mw_slope = NULL,
  angles = c(rals = 90, lals = 7),
  laser_wavelength = 670,
  solvent_ri = 1.405,
  second_virial = 0,
  mh_a = 0.7,
  flory_constant = 2.55e+23,
  window = NULL,
  elution_units = "mL",
  flow_rate = NULL,
  standard_mw_rel_error = 0,
  standard_mass_rel_error = 0,
  standard_dn_dc_rel_error = 0,
  standard_iv_rel_error = 0
)
```

## Arguments

- data:

  One row of baked data holding baseline-corrected curves on a shared
  elution axis. Delays must not have been corrected yet.

- ri_col:

  Name of the refractive index column, which is the reference for delays
  and broadening.

- scattering_cols:

  Named character vector of light scattering columns. The names must
  match `angles`, for example `c(rals = "rals_mv")`.

- visc_col:

  Name of the specific viscosity column from
  [`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)
  with its default constant, or `NULL`.

- injection_mass:

  Injected mass of the standard in mg. All of it is taken to elute
  inside `window`.

- mw:

  Weight-average molecular weight of the standard in g/mol.

- dn_dc:

  Refractive index increment of the standard in mL/g.

- intrinsic_visc:

  Intrinsic viscosity of the standard in dL/g, at the temperature and in
  the solvent of the run. Needed with `visc_col`. It also sets the size
  used to correct scattering at wide angles.

- dispersity:

  Mw/Mn of the standard.

- log_mw_slope:

  Slope of the column calibration as the fall in log10(MW) per mL, a
  positive number. Scattering weights the heavy side of even a narrow
  standard, so its peak comes early. With the slope that shift is not
  mistaken for a delay.

- angles:

  Named detection angles in degrees.

- laser_wavelength:

  Laser wavelength in nm.

- solvent_ri:

  Refractive index of the solvent.

- second_virial:

  Second virial coefficient of the standard in mol mL/g^2.

- mh_a:

  Mark-Houwink exponent of the standard, used for its size.

- flory_constant:

  Flory constant, see
  [`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md).

- window:

  Elution limits of the standard peak. Found automatically when `NULL`.
  Leave out solvent peaks.

- elution_units, flow_rate:

  Units of the elution axis and the flow rate in mL/min, as in
  [`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md).

- standard_mw_rel_error:

  Optional relative standard uncertainty of the standard's certified
  `mw` (default `0`).

- standard_mass_rel_error:

  Optional relative standard uncertainty of the standard's
  `injection_mass` (default `0`). Cancels in the ratio of scattering to
  RI constants when `second_virial = 0`, and otherwise propagates
  through the nonlinear virial correction.

- standard_dn_dc_rel_error:

  Optional relative standard uncertainty of the standard's `dn_dc`
  (default `0`).

- standard_iv_rel_error:

  Optional relative standard uncertainty of the standard's
  `intrinsic_visc` (default `0`).

## Value

An object of class `sec_detector_calibration`, a list with:

- `constants`: named vector. `ri` is the `instrument_constant` of
  [`step_sec_ri()`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md).
  Give the whole vector to
  [`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md)
  as `calibration_constants`; it uses the scattering constants and
  `viscometer`.

- `delay_volumes`: named by column, for
  [`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md).

- `broadening`: named by column, for
  [`step_sec_detector_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_broadening.md).

- `fit`: a tibble with the difference left between each detector and the
  reference after matching, as a fraction of the peak height.

## Details

A straight ratio of peak positions is not a delay. In a sample with
dispersity \\D\\ on a column with slope \\b\\ in ln(M) per mL, the
scattering peak leads the concentration peak by \\\ln(D)/b\\ even when
the cells share one volume, and the viscosity peak by \\a\ln(D)/b\\. For
a dispersity of 1.03 and a slope of 0.55 decades per mL that is 0.023
mL.

Verify the result with a second standard, preferably a broad one. Its
molecular weight should not depend on the standard used here.

## See also

[`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md)

Other sec-calibration:
[`load_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/load_sec_calibration.md),
[`measure_sec_mals_normalize()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_mals_normalize.md),
[`save_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/save_sec_calibration.md),
[`sec_calibration_standards`](https://jameshwade.github.io/measure.sec/reference/sec_calibration_standards.md),
[`sec_pmma_standards`](https://jameshwade.github.io/measure.sec/reference/sec_pmma_standards.md),
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md),
[`step_sec_broad_standard()`](https://jameshwade.github.io/measure.sec/reference/step_sec_broad_standard.md),
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md),
[`step_sec_universal_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_universal_cal.md)
