# Calculate UV/RI Ratio for Composition Analysis

`step_sec_uv_ri_ratio()` creates a *specification* of a recipe step that
calculates the ratio of UV to RI detector signals at each elution point.
This ratio is useful for detecting compositional heterogeneity in
copolymers and conjugates.

## Usage

``` r
step_sec_uv_ri_ratio(
  recipe,
  uv_col = NULL,
  ri_col = NULL,
  output_col = "uv_ri_ratio",
  min_signal = 0.01,
  smooth = TRUE,
  smooth_window = 5,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_uv_ri_ratio"),
  input_basis = c("auto", "detector_response", "normalized_concentration"),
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

- output_col:

  Name for the output ratio column. Default is `"uv_ri_ratio"`. The step
  stops with an error if the data already have a column with this name.

- min_signal:

  Minimum signal threshold (as fraction of max) below which ratio is set
  to `NA`. Default is 0.01 (1%). The threshold is a fraction of the
  maximum absolute RI value; its effective units are native RI-response
  units for raw mode and g/mL after conversion for normalized mode.

- smooth:

  Logical. Apply smoothing to the ratio? Default is `TRUE`.

- smooth_window:

  Window size for smoothing (number of points). Default is 5.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- input_basis:

  Input interpretation: `"auto"` (default) selects raw detector
  responses when both curves are untagged or explicitly declared
  `"detector_response"`, and normalized concentrations when both curves
  carry `"mass_concentration"` metadata; `"detector_response"` and
  `"normalized_concentration"` select a basis explicitly. A
  raw/concentration mix is rejected. In raw mode, a declared native unit
  is recorded during prep and must match on bake; untagged training
  curves do not constrain later raw declarations.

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

The UV/RI ratio provides a relative detector-response profile or an
apparent-concentration ratio across the molecular weight distribution:

\$\$Ratio(t) = \frac{UV(t)}{RI(t)}\$\$

In raw detector-response mode this is the ratio of the input detector
responses in their native units. In normalized-concentration mode both
curves are first converted to g/mL, so the ratio is dimensionless. In
neither mode is this ratio by itself a mass fraction; compositional
interpretation requires calibration of detector responses for the
components of interest.

`min_signal` is a fraction of the maximum absolute RI value. The
effective cutoff is therefore in raw RI detector units in raw-response
mode, or in g/mL after unit conversion in normalized-concentration mode.

**Applications:**

- Copolymer composition drift with molecular weight

- Block copolymer characterization

- PEGylation analysis (protein-PEG conjugates)

- Detection of chemical heterogeneity

- End-group analysis with UV labels

**Interpretation:**

- Constant ratio: Uniform composition across MW

- Increasing ratio with MW: More chromophore in higher MW species

- Decreasing ratio with MW: Less chromophore in higher MW species

## Note

Both UV and RI signals should be baseline-corrected and properly aligned
(using
[`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md))
before calculating the ratio.

## See also

Other sec-composition:
[`step_sec_composition()`](https://jameshwade.github.io/measure.sec/reference/step_sec_composition.md),
[`step_sec_conjugate()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conjugate.md)

## Examples

``` r
library(recipes)
library(measure)

# One styrene-acrylate copolymer. Only styrene absorbs strongly at 254 nm
run <- subset(sec_copolymer, sample_id == "Copoly-40S")

result <- recipe(
  ri_signal + uv_254_signal + elution_time ~ sample_id,
  data = run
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
  step_sec_uv_ri_ratio(uv_col = "uv", ri_col = "ri") |>
  prep() |>
  bake(new_data = NULL)

# The ratio is missing where the RI signal is too weak
summary(result$uv_ri_ratio[[1]]$value)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
#>   2.867   5.295   5.336   5.328   5.364   6.177     466 
```
