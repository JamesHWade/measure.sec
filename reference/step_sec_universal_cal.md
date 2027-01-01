# Universal Calibration for SEC

`step_sec_universal_cal()` creates a *specification* of a recipe step
that applies universal calibration to determine molecular weight from
retention data and either Mark-Houwink parameters or a measured
intrinsic viscosity.

## Usage

``` r
step_sec_universal_cal(
  recipe,
  measures = NULL,
  calibration = NULL,
  calibration_col = NULL,
  intrinsic_visc_col = NULL,
  K_sample = NULL,
  a_sample = NULL,
  K_standard = 0.000114,
  a_standard = 0.716,
  output_col = "mw_universal",
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_universal_cal"),
  viscosity_units = c("dL/g", "mL/g")
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of measure columns. The first one supplies the
  elution axis. If `NULL`, uses all measure columns.

- calibration:

  The calibration curve, as one of:

  - a data frame with a `retention` column and one of `log_mw` (log10
    molecular weight of the standards), `mw`, or `log_eta_m` (log10 of
    \[eta\]M). A cubic is fitted, so at least four different retention
    values are needed. If several of these columns are present, the
    first in this order is used.

  - an `lm` model that predicts the log10 molecular weight of the
    standards from `retention`.

- calibration_col:

  Name of a list column holding one calibration per sample, in either
  form above. Supply this or `calibration`, not both.

- intrinsic_visc_col:

  Optional measure column with the sample's intrinsic viscosity at each
  slice, from
  [`step_sec_intrinsic_visc()`](https://jameshwade.github.io/measure.sec/reference/step_sec_intrinsic_visc.md)
  or
  [`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md).
  When supplied, molecular weight comes from this measured viscosity,
  and `K_sample` and `a_sample` are not used.

- K_sample, a_sample:

  Mark-Houwink K and a (alpha) for the sample polymer. Required unless
  `intrinsic_visc_col` is supplied.

- K_standard:

  Mark-Houwink K for the calibration standard polymer. Default is
  0.000114 (polystyrene in THF, dL/g). Not used with `log_eta_m`.

- a_standard:

  Mark-Houwink a for the calibration standard. Default is 0.716
  (polystyrene in THF). Not used with `log_eta_m`.

- output_col:

  Name for the output molecular weight column. Default is
  `"mw_universal"`. The step stops with an error if the data already
  have a column with this name.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- viscosity_units:

  Unit shared by `K_standard`, `K_sample`, `log_eta_m` and the intrinsic
  viscosity curve: `"dL/g"` (default) or `"mL/g"`. The step stops with
  an error if the curve was recorded in the other unit.

## Value

An updated recipe with molecular weight calculated via universal
calibration.

## Details

Universal calibration is based on the principle that polymers with the
same hydrodynamic volume elute at the same retention time, regardless of
chemical structure. The hydrodynamic volume is proportional to \[eta\]M:

\$\$V_h \propto \[\eta\] \cdot M\$\$

**The Universal Calibration Curve:** \$\$\log(\[\eta\] \cdot
M)\_{sample} = \log(\[\eta\] \cdot M)\_{standard}\$\$

At the same retention volume, using Mark-Houwink equations: \$\$\[\eta\]
= K \cdot M^a\$\$

We can solve for sample MW: \$\$M\_{sample} = \left(\frac{K\_{std} \cdot
M\_{std}^{1+a\_{std}}}{K\_{sample}}\right)^{\frac{1}{1+a\_{sample}}}\$\$

With a measured intrinsic viscosity, the sample's Mark-Houwink
parameters are not needed: \$\$M\_{sample} = \frac{(\[\eta\] \cdot
M)\_{standard}}{\[\eta\]\_{sample}}\$\$

Slices without a positive intrinsic viscosity are `NA`.

**Mark-Houwink Parameters (THF, 25C, K in dL/g):**

- Polystyrene: K = 0.000114, a = 0.716

- PMMA: K = 0.000128, a = 0.690

- Polyisoprene: K = 0.000251, a = 0.728

- Polybutadiene: K = 0.000457, a = 0.693

## Note

Universal calibration requires:

- Known Mark-Houwink parameters for the standard, and for the sample
  unless its intrinsic viscosity is measured

- Calibration with narrow standards (typically polystyrene)

- Same solvent and temperature for all measurements

For absolute MW determination, consider using MALS detection instead.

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
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)

## Examples

``` r
if (FALSE) { # \dontrun{
library(recipes)
library(measure)

# Apply universal calibration to convert PS calibration to PMMA
rec <- recipe(~., data = pmma_data) |>
  step_measure_input_long(ri, location = vars(time), col_name = "ri") |>
  step_sec_baseline() |>
  step_sec_universal_cal(
    calibration = ps_calibration,
    K_sample = 0.000128,      # PMMA
    a_sample = 0.690,
    K_standard = 0.000114,    # PS (default)
    a_standard = 0.716
  ) |>
  prep()

# Use the measured intrinsic viscosity instead of K_sample and a_sample
rec <- recipe(~., data = triple_detector_data) |>
  step_sec_universal_cal(
    measures = "ri",
    calibration = ps_calibration,
    intrinsic_visc_col = "intrinsic_visc"
  ) |>
  prep()
} # }
```
