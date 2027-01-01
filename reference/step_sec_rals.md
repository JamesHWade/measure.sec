# Right-Angle Light Scattering Processing for SEC

`step_sec_rals()` creates a *specification* of a recipe step that
processes right-angle light scattering (RALS) signals for absolute
molecular weight.

## Usage

``` r
step_sec_rals(
  recipe,
  measures = NULL,
  concentration_col = NULL,
  angle = 90,
  laser_wavelength = 670,
  dn_dc = NULL,
  solvent_ri = 1.333,
  optical_constant = NULL,
  calibration_constant = NULL,
  output_mw = "mw_rals",
  min_signal = 0.01,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_rals"),
  concentration_unit = NULL,
  tails = c("fit", "none")
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of RALS measure columns. If `NULL`, the step searches
  for measure columns containing "rals".

- concentration_col:

  Name of the concentration measure column (from
  [`step_sec_concentration()`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md)
  or similar).

- angle:

  Detection angle in degrees. Default is 90.

- laser_wavelength:

  Laser wavelength in nm.

- dn_dc:

  Refractive index increment (mL/g). May be signed but must be finite
  and nonzero because the optical constant uses its square. Required
  unless `optical_constant` is provided.

- solvent_ri:

  Solvent refractive index. Default is 1.333 (water).

- optical_constant:

  Optional optical constant K; overrides dn/dc. K includes (dn/dc)^2 and
  uses units mol\*cm^2/g^2.

- calibration_constant:

  RALS instrument calibration constant. If `NULL`, results are in
  relative units. Otherwise it converts the detector signal to excess
  Rayleigh ratio in cm^-1.

- output_mw:

  Name for the molecular weight output column. The step stops with an
  error if the data already have a column with this name.

- min_signal:

  Minimum signal threshold (as fraction of max) below which MW is set to
  NA.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- concentration_unit:

  Unit of the concentration curve: "mg/mL" or "g/mL". When omitted, the
  training curve must record its unit. If prep infers the unit from that
  tag, baked curves must retain it. An explicit unit permits untagged
  baked curves, but any recorded tag must agree.

- tails:

  What to do with slices too noisy to give a molecular weight. `"fit"`
  continues the straight-line trend of log(M) against elution from the
  trusted slices, so that
  [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
  can use the whole peak. `"none"` leaves them missing. The step warns
  when more than 10% of the mass depends on the trend.

## Value

An updated recipe with the new step added.

## Details

RALS provides an estimate from a 90-degree detector. For a calibrated
signal, the estimate is \$\$M = R(\theta)/(Kc)\$\$ K = 4 pi^2 n_0^2
(dn/dc)^2/(N_A lambda_0^4), c is converted to g/mL, and lambda_0 is in
cm when calculating K. This is a single-angle estimate; it does not fit
multiple angles, extrapolate to zero angle, or estimate Rg. The particle
form factor is assumed to be approximately 1, so angular dependence must
be negligible. Without a detector calibration constant, the result is
relative and must not be interpreted as a molar mass.

## See also

Other sec-detectors:
[`step_sec_concentration()`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md),
[`step_sec_dad()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dad.md),
[`step_sec_dls()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dls.md),
[`step_sec_intrinsic_visc()`](https://jameshwade.github.io/measure.sec/reference/step_sec_intrinsic_visc.md),
[`step_sec_lals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_lals.md),
[`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md),
[`step_sec_ri()`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md),
[`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md),
[`step_sec_uv()`](https://jameshwade.github.io/measure.sec/reference/step_sec_uv.md),
[`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)

## Examples

``` r
library(recipes)
library(measure)

# A protein of 66,430 g/mol, whose signal is K * c * M at every point
time <- seq(8, 12, by = 0.05)
conc <- 2 * exp(-(time - 10)^2 / (2 * 0.3^2)) # mg/mL
dn_dc <- 0.185 # mL/g
K <- 4 * pi^2 * 1.333^2 * dn_dc^2 / (6.022e23 * 670e-7^4) # mol cm^2/g^2
run <- data.frame(
  sample_id = "BSA",
  time = time,
  conc_mg_ml = conc,
  rals_signal = K * conc / 1000 * 66430
)

result <- recipe(
  conc_mg_ml + rals_signal + time ~ sample_id,
  data = run
) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    conc_mg_ml,
    location = vars(time),
    col_name = "conc"
  ) |>
  step_measure_input_long(
    rals_signal,
    location = vars(time),
    col_name = "rals"
  ) |>
  step_sec_rals(
    measures = "rals",
    concentration_col = "conc",
    concentration_unit = "mg/mL",
    dn_dc = dn_dc,
    calibration_constant = 1
  ) |>
  prep() |>
  bake(new_data = NULL)

# Readings below 1% of the top signal have no molecular weight
range(result$mw_rals[[1]]$value, na.rm = TRUE)
#> [1] 66431.55 66431.55
```
