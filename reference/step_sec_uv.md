# UV Detector Processing for SEC

`step_sec_uv()` creates a *specification* of a recipe step that
processes UV detector signals for SEC analysis, including application of
extinction coefficients for concentration determination.

## Usage

``` r
step_sec_uv(
  recipe,
  measures = NULL,
  extinction_coef = NULL,
  extinction_column = NULL,
  wavelength = 280,
  path_length = 1,
  output_col = NULL,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_uv"),
  concentration_units = "mg/mL"
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of UV detector column names to process. If `NULL`,
  will look for columns containing "uv" in the name.

- extinction_coef:

  Extinction coefficient in mL/(mg*cm) or L/(g*cm). Can be:

  - A single numeric value applied to all samples

  - `NULL` to skip normalization (signal remains in AU)

- extinction_column:

  Character name of a column containing sample-specific extinction
  coefficients. Overrides `extinction_coef` if provided. Values must be
  positive and finite because a zero coefficient cannot be inverted to
  determine concentration from absorbance.

- wavelength:

  UV detection wavelength in nm. For documentation only.

- path_length:

  Path length of the flow cell in cm. Default is 1.0.

- output_col:

  Name for the output column. Default is to modify in place.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- concentration_units:

  Units for the signal after extinction normalization: mg/mL (default)
  or g/mL. This is ignored when extinction normalization is skipped.

## Value

An updated recipe with the new step added.

## Details

The UV detector measures absorbance according to the Beer-Lambert law:

\$\$A = \varepsilon \times c \times l\$\$

where:

- A is absorbance (AU)

- epsilon is a mass-specific extinction coefficient in mL/(mg\*cm)

- c is the concentration in mg/mL

- l is the path length (cm)

This step can convert UV absorbance to concentration-proportional
signals by dividing by the extinction coefficient and path length. With
the documented coefficient units, the result is mg/mL; set
concentration_units to g/mL to divide by 1000.

**Common UV applications in SEC:**

- Proteins at 280 nm (aromatic amino acids)

- Nucleic acids at 260 nm

- Conjugated polymers

- UV-active end groups or labels

**UV vs RI for concentration:**

- UV is more sensitive for chromophore-containing analytes

- UV response depends on chemical composition (may vary with MW)

- RI is more universal but less sensitive

- For accurate MW, combine both detectors

## See also

Other sec-detectors:
[`step_sec_concentration()`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md),
[`step_sec_dad()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dad.md),
[`step_sec_dls()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dls.md),
[`step_sec_intrinsic_visc()`](https://jameshwade.github.io/measure.sec/reference/step_sec_intrinsic_visc.md),
[`step_sec_lals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_lals.md),
[`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md),
[`step_sec_rals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_rals.md),
[`step_sec_ri()`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md),
[`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md),
[`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)

## Examples

``` r
library(recipes)
library(measure)

# One polystyrene sample
run <- subset(sec_triple_detect, sample_id == "PS-100K")

rec <- recipe(
  uv_signal + elution_time + extinction_coef ~ sample_id,
  data = run
) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    uv_signal,
    location = vars(elution_time),
    col_name = "uv"
  )

# One extinction coefficient for all samples
rec |>
  step_sec_uv(extinction_coef = 1.0, wavelength = 280) |>
  prep() |>
  bake(new_data = NULL)
#> # A tibble: 1 × 4
#>   sample_id extinction_coef          uv elution_time 
#>   <chr>               <dbl>      <meas> <list>       
#> 1 PS-100K               1.2 [2,001 × 2] <dbl [2,001]>

# A coefficient for each sample, from a column
rec |>
  step_sec_uv(extinction_column = "extinction_coef") |>
  prep() |>
  bake(new_data = NULL)
#> # A tibble: 1 × 4
#>   sample_id extinction_coef          uv elution_time 
#>   <chr>               <dbl>      <meas> <list>       
#> 1 PS-100K               1.2 [2,001 × 2] <dbl [2,001]>
```
