# Multi-Angle Light Scattering Processing for SEC

`step_sec_mals()` creates a *specification* of a recipe step that
processes single-angle or true multi-angle light scattering (MALS)
detector signals to compute absolute molecular weight and, when two or
more angles are supplied, radius of gyration (\\R_g\\) via Zimm, Debye,
or Berry angular extrapolation.

## Usage

``` r
step_sec_mals(
  recipe,
  mals_col = NULL,
  concentration_col = NULL,
  dn_dc = NULL,
  dn_dc_column = NULL,
  wavelength = 658,
  solvent_ri = 1.333,
  angles = 90,
  formalism = c("zimm", "debye", "berry"),
  calibration_constant = NULL,
  output_mw = "mw_mals",
  output_rg = NULL,
  min_signal = 0.01,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_mals"),
  concentration_unit = NULL,
  tails = c("fit", "none"),
  fit_order = 1L,
  second_virial = 0,
  normalization_factors = NULL,
  output_summary = NULL,
  reject_outliers = FALSE,
  dn_dc_rel_error = 0,
  calibration_constant_rel_error = 0,
  injection_mass_rel_error = 0,
  dn_dc_in_concentration = FALSE
)
```

## Arguments

- recipe:

  A recipe object.

- mals_col:

  Character vector of light-scattering measure column names: one column
  for single-angle approximation, or two or more aligned columns for
  full multi-angle Zimm/Debye/Berry angular regression.

- concentration_col:

  Name of the concentration measure column (from
  [`step_sec_concentration()`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md)
  or similar).

- dn_dc:

  Refractive index increment (mL/g). May be signed but must be finite
  and nonzero because the optical constant uses its square. Required for
  absolute MW unless `dn_dc_column` is provided.

- dn_dc_column:

  Column containing sample-specific finite, nonzero dn/dc values; either
  sign is valid.

- wavelength:

  Laser wavelength in nm. Default is 658 (common for MALS).

- solvent_ri:

  Solvent refractive index. Default is 1.333 (water). Common values:
  water = 1.333, THF = 1.407, toluene = 1.497.

- angles:

  Numeric vector of detection angles in degrees matching `mals_col`
  (default `90` for single-angle). Supply two or more distinct angles
  (e.g., `c(45, 90, 135)` or an 18-angle DAWN array) for multi-angle
  extrapolation.

- formalism:

  Angular extrapolation formalism: `"zimm"` (default), `"debye"`, or
  `"berry"`. Non-Zimm formalisms require at least 2 angles.

- calibration_constant:

  Factor(s) converting detector signal(s) to excess Rayleigh ratio
  (\\\mathrm{cm}^{-1}\\): either a single positive scalar (applied to
  all angles after normalization) or a numeric vector matching
  `mals_col`. If `NULL`, results are relative and uncalibrated.

- output_mw:

  Name for the molecular weight output column. Default is `"mw_mals"`.
  The step stops with an error if the data already have a column with
  this name. The same applies to `output_rg` and `output_summary`.

- output_rg:

  Optional name for the radius of gyration output column (in nm).
  Requires at least 2 angles; `NULL` omits `Rg`.

- min_signal:

  Minimum signal threshold (as fraction of max) below which MW is set to
  NA. Default is 0.01.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- concentration_unit:

  Unit of the concentration curve: `"mg/mL"` or `"g/mL"`. When omitted,
  the training curve must record its unit. If prep infers the unit from
  that tag, baked curves must retain it. An explicit unit permits
  untagged baked curves, but any recorded tag must agree.

- tails:

  What to do with slices too noisy to give a molecular weight. `"fit"`
  continues the straight-line trend of log(M) against elution from the
  trusted slices, so that
  [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
  can use the whole peak. `"none"` leaves them missing. The step warns
  when more than 10% of the mass depends on the trend.

- fit_order:

  Polynomial order in \\\sin^2(\theta/2)\\ for multi-angle fits: `1L`
  (default, linear) or `2L` (quadratic; requires at least 3 angles).

- second_virial:

  Second virial coefficient \\A_2\\ in \\\mathrm{mol\\mL/g^2}\\ (default
  `0`).

- normalization_factors:

  Optional per-angle photodiode normalization factors from
  [`measure_sec_mals_normalize()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_mals_normalize.md)
  or a numeric vector matching `mals_col`, applied prior to
  `calibration_constant`.

- output_summary:

  Optional name of a list column storing per-injection multi-angle
  diagnostics (`mw_area`, `rg_z_nm`, `rg_w_nm`, `angular_r2_median`,
  `n_outlier_angles`, `isotropic_fraction`, `extrapolated_mass`).

- reject_outliers:

  Logical. In multi-angle mode (with at least `fit_order + 3` angles),
  reject single-angle dust spikes via robust MAD residual screening?
  Default is `FALSE`.

- dn_dc_rel_error:

  Optional relative standard uncertainty of `dn_dc` (e.g. `0.02` for
  2%), propagated into
  [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
  when `include_uncertainty = TRUE`. Default is `0`.

- calibration_constant_rel_error:

  Optional relative standard uncertainty of `calibration_constant`.
  Default is `0`.

- injection_mass_rel_error:

  Optional relative standard uncertainty of injected mass (for
  mass-normalized concentration). Default is `0`.

- dn_dc_in_concentration:

  Logical. Set `TRUE` when `concentration_col` comes from a calibrated
  RI detector sharing `dn_dc`. At zero second virial coefficient the
  sensitivity magnitude is 1 for shared and 2 for independent
  concentration (the default).

## Value

An updated recipe with absolute MW (and optional `Rg` / summary) columns
at each elution point. With no calibration constant the output is
explicitly uncalibrated.

## Details

Use unique scattering columns. Unnamed angles and per-detector factors
follow column order. Named vectors must identify every detector exactly
once. A normalization object must also match each detector's angle. Use
an unnamed scalar for a calibration constant shared by all detectors.

Calibrated light scattering determines absolute molar mass without
polymer standards using the Rayleigh-Gans-Debye relation:

\$\$\frac{K \cdot c}{R(\theta)} = \frac{1}{M_w P(\theta)} + 2A_2 c\$\$

where \\K = \frac{4\pi^2 n_0^2 (dn/dc)^2}{N_A \lambda_0^4}\\.

With a single angle, the step uses the \\P(\theta) \approx 1\\
approximation. With two or more angles, each slice is fitted across \\u
= \sin^2(\theta/2)\\ using weighted regression in the selected
formalism:

- **Zimm**: \\K c / R\_{\mathrm{eff}}(\theta)\\ vs \\u\\

- **Debye**: \\R\_{\mathrm{eff}}(\theta) / (K c)\\ vs \\u\\

- **Berry**: \\\sqrt{K c / R\_{\mathrm{eff}}(\theta)}\\ vs \\u\\
  (recommended for large polymers with \\R_g \> 50\text{ nm}\\)

## See also

[`measure_sec_mals_normalize()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_mals_normalize.md),
[`measure_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_conformation.md)

Other sec-detectors:
[`step_sec_concentration()`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md),
[`step_sec_dad()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dad.md),
[`step_sec_dls()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dls.md),
[`step_sec_intrinsic_visc()`](https://jameshwade.github.io/measure.sec/reference/step_sec_intrinsic_visc.md),
[`step_sec_lals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_lals.md),
[`step_sec_rals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_rals.md),
[`step_sec_ri()`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md),
[`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md),
[`step_sec_uv()`](https://jameshwade.github.io/measure.sec/reference/step_sec_uv.md),
[`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)
