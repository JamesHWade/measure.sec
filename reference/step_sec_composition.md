# Calculate Copolymer Composition from Detector Signals

`step_sec_composition()` creates a *specification* of a recipe step that
calculates the weight fraction of components in a copolymer or blend
using UV and RI detector signals with known response factors.

## Usage

``` r
step_sec_composition(
  recipe,
  uv_col = NULL,
  ri_col = NULL,
  component_a_uv,
  component_a_ri,
  component_b_uv,
  component_b_ri,
  output_col = "composition_a",
  min_signal = 0.01,
  clip = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_composition"),
  input_basis = c("detector_response", "normalized_concentration"),
  uv_concentration_unit = NULL,
  ri_concentration_unit = NULL
)
```

## Arguments

- recipe:

  A recipe object.

- uv_col:

  Name of the UV detector measure column.

- ri_col:

  Name of the RI detector measure column.

- component_a_uv, component_b_uv:

  UV response coefficients for components A and B, calibrated in the
  selected input-channel basis per g/mL.

- component_a_ri, component_b_ri:

  RI response coefficients for components A and B, calibrated in the
  selected input-channel basis per g/mL.

- output_col:

  Name for the output composition column. Default is `"composition_a"`.
  Contains weight fraction of component A (0-1). The step stops with an
  error if the data already have a column with this name.

- min_signal:

  Minimum signal threshold (as fraction of max) below which composition
  is set to `NA`. Default is 0.01. The threshold is a fraction of the
  maximum absolute RI value; its effective units are native RI-response
  units for raw mode and g/mL after conversion for normalized mode.

- clip:

  Logical. Clip composition values to \[0, 1\] range? Default is `TRUE`.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- input_basis:

  Input interpretation: `"detector_response"` (default) uses raw UV and
  RI detector responses, whether untagged or explicitly declared
  `"detector_response"`; `"normalized_concentration"` uses apparent
  concentration channels and converts them to g/mL before calculating
  composition. In raw mode, a declared native unit is recorded during
  prep and must match on bake; untagged training curves do not constrain
  later raw declarations.

- uv_concentration_unit, ri_concentration_unit:

  Each concentration unit is either `"mg/mL"` or `"g/mL"`. Prep can read
  it from a `mass_concentration` declaration or a legacy
  `sec_concentration_unit` tag. When prep reads a unit, bake requires
  the same recorded unit on new data. Supply the unit explicitly for an
  untagged concentration curve. Any recorded unit must agree. Leave both
  arguments `NULL` for raw detector responses.

## Value

An updated recipe with the new step added.

## Details

For a two-component system, the detector signals are:

\$\$UV = u_A c_A + u_B c_B, \qquad RI = r_A c_A + r_B c_B\$\$

where `c_A` and `c_B` are the component mass concentrations in g/mL. The
coefficients `u_A`, `u_B`, `r_A`, and `r_B` are the response
coefficients for the selected `input_basis`, measured in the same
input-channel basis per g/mL. In raw detector-response mode these are
calibrated detector responses per g/mL; in normalized-concentration mode
they are calibrated apparent channel responses per g/mL. They are not
inferred from physical extinction coefficients or `dn/dc` values.

Composition is calculated by solving the two-response linear system and
converting the recovered component concentrations to a mass fraction:

\$\$c_A = \frac{UV r_B - u_B RI}{u_A r_B - u_B r_A}, \qquad c_B =
\frac{u_A RI - UV r_A}{u_A r_B - u_B r_A}, \qquad w_A = \frac{c_A}{c_A +
c_B}\$\$

The response matrix must be identifiable: the component response vectors
cannot be proportional. A zero coefficient is allowed when the full
matrix remains identifiable.

`min_signal` is a fraction of the maximum absolute RI value. The
effective cutoff is therefore in raw RI detector units for
`"detector_response"`, or in g/mL after unit conversion for
`"normalized_concentration"`.

**Common Applications:**

- Styrene-acrylate copolymers (styrene is UV-active)

- Block copolymers with different chromophore content

- PEGylated proteins (protein at 280nm, PEG is UV-transparent)

- Polymer blends with known compositions

Calibrate each response coefficient from the measured channel output of
a pure-component standard at known concentrations in g/mL. A literature
extinction coefficient or `dn/dc` value alone is not a substitute;
account for path length, instrument calibration, and signal scaling when
relating it to the actual input-channel values.

## Note

The response coefficients must be calibrated for the selected input
basis and the same g/mL concentration denominator. Raw detector
responses and normalized concentration channels are separate models;
switching between them requires recalibrating all four coefficients. If
both channels have been normalized to the same mass concentration
response for both components, the response matrix is singular and
composition is not identifiable from those channels.

## See also

Other sec-composition:
[`step_sec_conjugate()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conjugate.md),
[`step_sec_uv_ri_ratio()`](https://jameshwade.github.io/measure.sec/reference/step_sec_uv_ri_ratio.md)

## Examples

``` r
library(recipes)
library(measure)

# Two styrene-acrylate copolymers
runs <- subset(sec_copolymer, sample_id %in% c("Copoly-40S", "Copoly-80S"))

# The response of each component is the top signal of its homopolymer. This
# works because every run here has the same top concentration
ps <- subset(sec_copolymer, sample_id == "PS-Homo")
pa <- subset(sec_copolymer, sample_id == "PA-Homo")

result <- recipe(
  ri_signal + uv_254_signal + elution_time ~ sample_id,
  data = runs
) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_measure_input_long(
    uv_254_signal,
    location = vars(elution_time),
    col_name = "uv"
  ) |>
  step_sec_baseline(measures = c("ri", "uv")) |>
  step_sec_composition(
    uv_col = "uv",
    ri_col = "ri",
    component_a_uv = max(ps$uv_254_signal),
    component_a_ri = max(ps$ri_signal),
    component_b_uv = max(pa$uv_254_signal),
    component_b_ri = max(pa$ri_signal),
    min_signal = 0.1,
    output_col = "styrene"
  ) |>
  prep() |>
  bake(new_data = NULL)

# Weight fraction of styrene, which is 0.4 and 0.8 in these copolymers
vapply(result$styrene, function(x) mean(x$value, na.rm = TRUE), numeric(1))
#> [1] 0.4030609 0.8064764
```
