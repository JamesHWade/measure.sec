# Calculate Intrinsic Viscosity for SEC

`step_sec_intrinsic_visc()` creates a *specification* of a recipe step
that calculates intrinsic viscosity (\[eta\]) from specific viscosity
and concentration at each elution point.

## Usage

``` r
step_sec_intrinsic_visc(
  recipe,
  specific_visc_col = NULL,
  concentration_col = NULL,
  output_col = "intrinsic_visc",
  min_concentration = 1e-06,
  units = c("dL/g", "mL/g"),
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_intrinsic_visc"),
  concentration_unit = NULL
)
```

## Arguments

- recipe:

  A recipe object.

- specific_visc_col:

  Name of the specific viscosity measure column (from
  [`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)).

- concentration_col:

  Name of the concentration measure column.

- output_col:

  Name for the intrinsic viscosity output column. Default is
  `"intrinsic_visc"`. The step stops with an error if the data already
  have a column with this name.

- min_concentration:

  Minimum concentration threshold in mg/mL below which intrinsic
  viscosity is set to `NA`. Default is `1e-6` mg/mL.

- units:

  Output units for intrinsic viscosity. Default is `"dL/g"`. Common
  alternatives are `"mL/g"` (100 mL/g equals 1 dL/g).

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- concentration_unit:

  Unit of the concentration curve: `"mg/mL"` or `"g/mL"`. If omitted,
  the curve must carry a `mass_concentration` declaration with a valid
  unit, either through measurement value metadata or the legacy
  `sec_concentration_unit` attribute. An explicit unit must agree with
  any recorded unit. When prep infers the unit from the training
  declaration, baked curves must retain that declaration. With an
  explicit unit, baked curves may be untagged, but any recorded
  declaration must agree.

## Value

An updated recipe with the new step added, containing intrinsic
viscosity at each elution point.

## Details

Intrinsic viscosity is defined as the limit of reduced viscosity at
infinite dilution:

\$\$\[\eta\] = \lim\_{c \to 0} \frac{\eta\_{sp}}{c}\$\$

In SEC, each elution slice has very low concentration, so the
approximation \[eta\] = eta_sp / c is valid.

The concentration curve is converted to g/mL before division, so the
unscaled result is in mL/g. The requested `units` then converts that
result to either mL/g or dL/g. The low-concentration cutoff is specified
in mg/mL.

**Applications of Intrinsic Viscosity:**

- Universal Calibration: log(\[eta\] \* M) is linear with retention
  volume, allowing calibration transfer between polymer types

- Mark-Houwink Equation: \[eta\] = K \* M^a, where K and a are polymer-
  and solvent-specific constants

- Branching Analysis: g' = \[eta\]\_branched / \[eta\]\_linear provides
  information about long-chain branching

- Polymer Conformation: The scaling exponent in \[eta\] vs M reveals
  chain conformation (coil, rod, sphere)

**Typical Intrinsic Viscosity Values (dL/g):**

- Polystyrene in THF (MW 100k): ~0.5

- PEG in water (MW 10k): ~0.2

- Proteins: 0.03-0.05 (globular), 0.2-1.0 (denatured)

## See also

[`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)
for specific viscosity calculation

Other sec-detectors:
[`step_sec_concentration()`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md),
[`step_sec_dad()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dad.md),
[`step_sec_dls()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dls.md),
[`step_sec_lals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_lals.md),
[`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md),
[`step_sec_rals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_rals.md),
[`step_sec_ri()`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md),
[`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md),
[`step_sec_uv()`](https://jameshwade.github.io/measure.sec/reference/step_sec_uv.md),
[`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)

## Examples

``` r
library(recipes)
library(measure)

# Polystyrene with an intrinsic viscosity of 0.5 dL/g, measured on a
# viscometer whose inlet pressure drifts up from 30 kPa
time <- seq(12, 18, by = 0.05)
conc <- exp(-(time - 15)^2 / (2 * 0.4^2)) # mg/mL
specific_visc <- 0.5 * conc / 10 # 1 mg/mL is 0.1 g/dL
inlet <- 30 + 0.01 * (time - 12)
run <- data.frame(
  sample_id = "PS",
  time = time,
  conc_mg_ml = conc,
  ip_signal = inlet,
  dp_signal = specific_visc * inlet / (4 + 2 * specific_visc)
)

result <- recipe(
  dp_signal + ip_signal + conc_mg_ml + time ~ sample_id,
  data = run
) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    dp_signal,
    location = vars(time),
    col_name = "dp"
  ) |>
  step_measure_input_long(
    ip_signal,
    location = vars(time),
    col_name = "ip"
  ) |>
  step_measure_input_long(
    conc_mg_ml,
    location = vars(time),
    col_name = "conc"
  ) |>
  step_sec_viscometer(dp_col = "dp", ip_col = "ip") |>
  step_sec_intrinsic_visc(
    specific_visc_col = "specific_visc",
    concentration_col = "conc",
    concentration_unit = "mg/mL"
  ) |>
  prep() |>
  bake(new_data = NULL)

range(result$intrinsic_visc[[1]]$value, na.rm = TRUE)
#> [1] 0.5 0.5
```
