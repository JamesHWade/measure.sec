# Triple detection: molecular weight, viscosity and size at each slice

`step_sec_triple_detection()` creates a *specification* of a recipe step
that combines a concentration curve, one or two light scattering angles
and a viscometer. It returns the absolute molecular weight, intrinsic
viscosity, radius of gyration and hydrodynamic radius along the elution
axis.

## Usage

``` r
step_sec_triple_detection(
  recipe,
  concentration_col = "ri",
  scattering_cols = c(rals = "rals"),
  visc_col = "specific_visc",
  dn_dc = NULL,
  dn_dc_column = NULL,
  calibration_constants,
  angles = c(rals = 90, lals = 7),
  laser_wavelength = 670,
  solvent_ri = 1.405,
  second_virial = 0,
  mh_a = 0.7,
  flory_constant = 2.55e+23,
  tails = c("fit", "none"),
  max_error = 0.1,
  min_signal = 0.01,
  output_mw = "mw_triple",
  output_iv = "intrinsic_visc",
  output_rg = "rg",
  output_rh = "rh",
  output_summary = ".triple_detection",
  viscosity_units = c("dL/g", "mL/g"),
  concentration_unit = NULL,
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = NULL,
  injection_mass_rel_error = 0,
  dn_dc_in_concentration = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_triple_detection")
)
```

## Arguments

- recipe:

  A recipe object.

- concentration_col:

  Name of the concentration measure column.

- scattering_cols:

  Named character vector of baseline-corrected light scattering columns.
  The names must match `angles` and `calibration_constants`, for example
  `c(rals = "rals", lals = "lals")`.

- visc_col:

  Name of the specific viscosity column from
  [`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md).

- dn_dc:

  Refractive index increment in mL/g.

- dn_dc_column:

  Column of sample-specific dn/dc values, used in place of `dn_dc`.

- calibration_constants:

  Named vector that turns each scattering signal into excess Rayleigh
  ratio in 1/cm. An element called `viscometer`, when present,
  multiplies `visc_col`; leave `viscometer_constant` at 1 in
  [`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)
  so that it is not applied twice. The `constants` of
  [`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md)
  can be given as they are.

- angles:

  Named detection angles in degrees.

- laser_wavelength:

  Laser wavelength in nm.

- solvent_ri:

  Refractive index of the solvent, for example 1.405 for THF and 1.333
  for water.

- second_virial:

  Second virial coefficient in mol mL/g^2. The default of zero is
  adequate at the low concentrations of most separations.

- mh_a:

  Mark-Houwink exponent of the sample in the solvent, used to estimate
  chain expansion. Its influence is small.

- flory_constant:

  Flory constant in 1/mol for the radius of gyration and viscosity in
  mL/g, before the correction for chain expansion.

- tails:

  What to do with slices too noisy to give a molecular weight. `"fit"`
  continues the trend of the trusted slices; `"none"` leaves them
  missing, which
  [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
  does not accept.

- max_error:

  Largest relative standard error of a trusted slice.

- min_signal:

  Smallest trusted signal as a fraction of the maximum.

- output_mw, output_iv, output_rg, output_rh:

  Names of the new columns for molecular weight (g/mol), intrinsic
  viscosity (`viscosity_units`), radius of gyration (nm) and
  hydrodynamic radius (nm). The step stops with an error if the data
  already have one of its output columns.

- output_summary:

  Name of a list column with one tibble per injection, described below.

- viscosity_units:

  `"dL/g"` or `"mL/g"`.

- concentration_unit:

  Unit of the concentration curve, `"mg/mL"` or `"g/mL"`. Needed only
  when the curve does not record it.

- dn_dc_rel_error:

  Optional relative standard uncertainty of the sample's `dn_dc`,
  propagated into
  [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
  when `include_uncertainty = TRUE`. Default is `0`.

- calibration_constant_rel_error:

  Optional relative standard uncertainty of the scattering/RI
  calibration constants. Automatically populated when a
  [`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md)
  object with standard uncertainties is supplied to
  `calibration_constants`. Default is `0`.

- injection_mass_rel_error:

  Optional relative standard uncertainty of injected mass (when
  concentration relies on injected mass rather than calibrated RI).
  Default is `0`.

- dn_dc_in_concentration:

  Logical. `TRUE` (default for triple detection with calibrated RI) if
  `concentration_col` shares `dn_dc` (sensitivity 1); `FALSE` if
  concentration is independent of `dn_dc` (sensitivity 2).

- role:

  Not used by this step.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

## Value

An updated recipe with the new step added.

## Details

**Large molecules.** Light scattered at 90 degrees from a coil larger
than about 10 nm partly cancels, so a plain 90-degree result reads low.
In simulated samples it was 18% low at 500,000 g/mol and 45% low at 2
million. This step estimates the size of the coil from its viscosity and
corrects for it, repeating until the molecular weight settles (Haney,
below):

\$\$M = \frac{R\_\theta}{K c P(\theta)}, \quad R_g = \frac{1}{\sqrt
6}\left(\frac{\[\eta\] M}{\Phi}\right)^{1/3}\$\$

\\P\\ is the Debye function of a random coil and \\\Phi\\ carries the
Ptitsyn-Eizner correction for chain expansion. The correction assumes
flexible linear or lightly branched chains. Use a low angle for compact,
rigid or very large molecules. With two angles the step weights each by
its noise and moves towards the low angle as the correction grows.

**Intrinsic viscosity** is \\\sqrt{2(\eta\_{sp} -
\ln(1+\eta\_{sp}))}/c\\, the Solomon-Ciuta relation, which removes most
of the effect of concentration.

**Noisy tails.** Light scattering is weak where molecules are small, and
concentration is weak where they are large. Slices whose error exceeds
`max_error` are replaced by a straight line of log(M) against elution
fitted to the trusted slices. The line may not pass three times the
outermost trusted values. Slices without a reading stay missing. The
step warns when more than 10% of the mass depends on the line. Mn and Mz
are the averages most affected.

**Summary.** Each tibble holds `mw_area` and `iv_area`, which come from
ratios of peak areas and need no tails. `mw_area` should agree with Mw
from
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md);
a difference points to a delay, broadening or baseline problem.
`mz_area` weights slices by scattering, `form_factor_min` is the
strongest size correction applied (1 means none), `mw_by_angle` gives Mw
from each angle alone over the trusted slices when there are two angles,
`measured_start` and `measured_end` bound the trusted slices, and
`extrapolated_mass` and `extrapolated_iv` give the share of mass outside
them.

**Two angles.** Each angle should give the same molecular weight once
the size correction is made. The step warns when they differ by more
than 10%. The usual causes are detector constants from another date or
gain setting, a baseline that does not fit one detector, and dust in the
low-angle signal. Averages then depend on which angle dominates, so find
the cause before using them.

Run
[`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md)
before this step, so that both use the same limits. Correct delays with
[`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md),
and unequal peak widths with
[`step_sec_detector_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_broadening.md),
first.

## References

Haney, M. A. SEC-viscometry-right angle light scattering
(SEC-VISC-RALS). Waters library reference 990896.

Viscotek Model 302 TDA detectors instrument manual, appendix A, for the
iteration and the Flory constant.

## See also

[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md),
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)

Other sec-detectors:
[`step_sec_concentration()`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md),
[`step_sec_dad()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dad.md),
[`step_sec_dls()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dls.md),
[`step_sec_intrinsic_visc()`](https://jameshwade.github.io/measure.sec/reference/step_sec_intrinsic_visc.md),
[`step_sec_lals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_lals.md),
[`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md),
[`step_sec_rals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_rals.md),
[`step_sec_ri()`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md),
[`step_sec_uv()`](https://jameshwade.github.io/measure.sec/reference/step_sec_uv.md),
[`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)
