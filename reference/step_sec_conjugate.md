# Multi-Detector Conjugate and Copolymer Absolute Molar Mass for SEC

`step_sec_conjugate()` creates a *specification* of a recipe step that
combines calibrated UV, differential RI, and single- or multi-angle
light scattering (MALS) signals to determine slice-by-slice composition
and absolute molar masses for two-component macromolecular conjugates or
copolymers whose `dn/dc` and extinction coefficient vary across elution
(for example PEGylated proteins, glycoproteins, antibody-drug
conjugates, membrane protein-detergent complexes, and styrene-acrylate
copolymers).

## Usage

``` r
step_sec_conjugate(
  recipe,
  uv_col = "uv",
  ri_col = "ri",
  mals_col = "mals",
  dn_dc_a,
  dn_dc_b,
  ext_a,
  ext_b,
  ri_constant = 1,
  path_length = 1,
  angles = 90,
  formalism = c("zimm", "debye", "berry"),
  fit_order = 1L,
  wavelength = 658,
  solvent_ri = 1.333,
  calibration_constant = 1,
  normalization_factors = NULL,
  min_signal = 0.02,
  clip_fraction = TRUE,
  output_mw = "mw_total",
  output_mw_a = "mw_a",
  output_mw_b = "mw_b",
  output_fraction_a = "fraction_a",
  output_conc = "conc_total",
  output_rg = NULL,
  output_summary = ".conjugate_summary",
  elution_units = "mL",
  flow_rate = NULL,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_conjugate")
)
```

## Arguments

- recipe:

  A recipe object.

- uv_col:

  Name of the baseline-corrected UV absorbance measure column.

- ri_col:

  Name of the baseline-corrected differential RI measure column.

- mals_col:

  Character vector of baseline-corrected light-scattering measure column
  names (one column for single-angle, or two or more aligned columns for
  multi-angle Zimm/Debye/Berry angular extrapolation).

- dn_dc_a, dn_dc_b:

  Specific refractive index increments (mL/g) of components A and B.

- ext_a, ext_b:

  UV extinction coefficients of components A and B in
  \\\mathrm{mL/(g\cdot cm)}\\ (note: \\1\text{ mL/(mg}\cdot\text{cm}) =
  1000\text{ mL/(g}\cdot\text{cm})\\). Either may be zero (e.g.
  `ext_b = 0` for UV-transparent PEG or glycan) as long as the 2x2
  response matrix is non-singular.

- ri_constant:

  Factor converting `ri_col` values to refractive index difference
  \\\Delta n\\ (default `1`, assuming `ri_col` is already in \\\Delta
  n\\ units).

- path_length:

  UV flow-cell path length in cm (default `1.0`).

- angles:

  Numeric vector of scattering detection angles in degrees matching
  `mals_col` (default `90`).

- formalism:

  Multi-angle extrapolation formalism (`"zimm"`, `"debye"`, `"berry"`).
  Used when `length(angles) >= 2L`.

- fit_order:

  Angular polynomial order (`1L` or `2L`) for multi-angle fits. Default
  is `1L`.

- wavelength:

  Laser wavelength in nm (default `658`).

- solvent_ri:

  Solvent refractive index (default `1.333`).

- calibration_constant:

  Positive calibration factor(s) converting `mals_col` to excess
  Rayleigh ratio (\\\mathrm{cm}^{-1}\\).

- normalization_factors:

  Optional per-angle normalization factors from
  [`measure_sec_mals_normalize()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_mals_normalize.md)
  or a numeric vector matching `mals_col`.

- min_signal:

  Minimum fraction of maximum total concentration below which slice
  values are set to `NA` (default `0.02`).

- clip_fraction:

  Logical. Clip component weight fractions to `[0, 1]`? Default is
  `TRUE`.

- output_mw, output_mw_a, output_mw_b, output_fraction_a, output_conc:

  Output measure column names for total MW (g/mol), component A MW,
  component B MW, component A weight fraction, and total mass
  concentration (g/mL). The step stops with an error if the data already
  have one of its output columns.

- output_rg:

  Optional output column name for radius of gyration (nm) when
  `length(angles) >= 2L`.

- output_summary:

  Name of list column storing per-injection summary tibbles (`mw_total`,
  `mn_total`, `mw_a`, `mw_b`, `weight_fraction_a`, `total_mass_mg`).
  Default is `".conjugate_summary"`.

- elution_units:

  Units of the chromatogram elution axis used to convert slice widths
  into mL for `total_mass_mg`: `"mL"` (default), `"uL"`, `"min"`, or
  `"s"`.

- flow_rate:

  Volumetric flow rate in mL/min. Required when `elution_units` is
  `"min"` or `"s"`.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

## Value

An updated recipe adding absolute conjugate/copolymer molar mass,
composition, concentration, and summary columns.

## Details

Use unique scattering columns. Unnamed angles and per-detector factors
follow column order. Named vectors must identify every detector exactly
once. A normalization object must also match each detector's angle. Use
an unnamed scalar for a calibration constant shared by all detectors.

At each elution slice, component concentrations \\c_A\\ and \\c_B\\
(g/mL) solve the exact 2x2 Beer-Lambert / differential-refractometry
system: \$\$\Delta n = (dn/dc)\_A c_A + (dn/dc)\_B c_B, \qquad
A\_{\mathrm{UV}} / l = \varepsilon_A c_A + \varepsilon_B c_B\$\$
yielding total concentration \\c = c_A + c_B\\, weight fraction \\w_A =
c_A / c\\, and slice-dependent optical refractive increment
\\(dn/dc)\_{\mathrm{eff}} = w_A (dn/dc)\_A + (1 - w_A)(dn/dc)\_B\\.

Using \\K\_{\mathrm{eff}}(V) \propto (dn/dc)\_{\mathrm{eff}}^2\\, light
scattering yields total absolute molar mass \\M\_{\mathrm{total}}(V)\\,
component A molar mass \\M_A(V) = w_A(V) M\_{\mathrm{total}}(V)\\, and
component B molar mass \\M_B(V) = (1 - w_A(V)) M\_{\mathrm{total}}(V)\\.

## References

Wen, J., Arakawa, T., & Philo, J. S. (1996). Size-exclusion
chromatography with on-line light-scattering, absorbance, and refractive
index detectors for studying proteins and their interactions.
*Analytical Biochemistry*, 240(2), 155-166.

Slotboom, D. J., Duurkens, R. H., Olieman, K., & Erkens, G. B. (2008).
Static light scattering to characterize membrane proteins in detergent
solution. *Methods*, 46(2), 73-82.

## See also

[`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md),
[`step_sec_composition()`](https://jameshwade.github.io/measure.sec/reference/step_sec_composition.md)

Other sec-composition:
[`step_sec_composition()`](https://jameshwade.github.io/measure.sec/reference/step_sec_composition.md),
[`step_sec_uv_ri_ratio()`](https://jameshwade.github.io/measure.sec/reference/step_sec_uv_ri_ratio.md)
