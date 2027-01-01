# Convert Detector Signal to Concentration

`step_sec_concentration()` creates a *specification* of a recipe step
that converts detector signals to absolute concentration values using
calibration factors and injection parameters.

## Usage

``` r
step_sec_concentration(
  recipe,
  measures = NULL,
  detector = c("ri", "uv", "auto"),
  injection_volume = NULL,
  injection_mass = NULL,
  sample_concentration = NULL,
  flow_rate = 1,
  concentration_units = "mg/mL",
  normalize_to_mass = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_concentration"),
  elution_units = "min"
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of detector column names to convert. If `NULL`, will
  convert all measure columns.

- detector:

  Type of detector signal being converted:

  - `"ri"`: Refractive index detector (assumes dn/dc normalized)

  - `"uv"`: UV detector (assumes extinction coefficient normalized)

  - `"auto"`: Attempt to detect from column names

- injection_volume:

  Injection volume in uL. Required for absolute concentration
  calculation.

- injection_mass:

  Injected mass in mg. Alternative to using `sample_concentration` and
  `injection_volume`.

- sample_concentration:

  Sample concentration in mg/mL. Used with `injection_volume` to
  calculate injected mass.

- flow_rate:

  Flow rate in mL/min for peak area calculations.

- concentration_units:

  Output concentration units: `"mg/mL"` (default) or `"g/mL"`. Units are
  recorded on the output measure column when mass normalization is
  performed.

- normalize_to_mass:

  Logical. If `TRUE`, normalize the chromatogram so that the total area
  equals the injected mass. Default is `TRUE`.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- elution_units:

  Units of each curve's raw `location` axis: `"min"`, `"s"`, `"mL"`, or
  `"uL"`. The default interprets locations as minutes. Axis coordinates
  are preserved; any axis-unit declaration from a measurement record
  must be supplied explicitly here.

## Value

An updated recipe with the new step added.

## Details

This step converts detector response (after dn/dc or extinction
coefficient normalization) to absolute concentration using the injected
mass and the positive sampled area. `elution_units` declares the units
of the existing location coordinates without changing them:

\$\$c(x) = \frac{S(x) \times m\_{inj}}{A \times k}\$\$

Here `A` is the trapezoidal positive signal area on the raw sampled
axis, and `k` is millilitres per raw axis unit: `flow_rate` for minutes,
`flow_rate / 60` for seconds, `1` for millilitres, and `0.001` for
microlitres. `flow_rate` is in mL/min. A non-null flow is always
validated; it is required only when a time-axis conversion needs it.
When `normalize_to_mass = FALSE`, no axis execution or flow conversion
occurs.

[`measure_record()`](https://jameshwade.github.io/measure/reference/measure_record.html)
stores an axis declaration separately from the measure curves. This step
does not read or reconcile that record field; translate it to
`elution_units` explicitly. Binary64 spacings or widths already lost in
the supplied coordinates cannot be recovered.

Location and value columns must be plain numeric vectors of equal
length, with at least two finite samples on a strictly monotonic axis.
Increasing, decreasing, and irregular axes are accepted.

**Workflow for concentration determination:**

1.  Baseline correct the chromatogram

2.  Apply detector-specific normalization (dn/dc or extinction
    coefficient)

3.  Apply this step with known injection parameters

4.  Result: concentration at each elution point

Mass normalization excludes negative signal points from the integrated
area and sets those output points to zero. When any points are excluded,
the bake reports their count and percentage so the baseline correction
can be reviewed.

When a selected measure column contains negative points, baking emits
one warning with class `measure_sec_negative_signal_clipped`. The
warning's `column` field is the affected column name, and its
`diagnostics` field is a tibble with one row for every curve in the
current bake data, including curves without negative points. Its columns
are `row` (the one-based row position in the current bake data),
`negative_points`, `points`, `positive_area`, `negative_area`, and
`excluded_fraction`. The two area columns use the curve's signal units
times the declared raw axis unit. Positive and negative samples are
clipped separately before trapezoidal integration on the sampled axis;
this uses the sampled clipped ordinates rather than interpolating zero
crossings. `excluded_fraction` is calculated separately for each curve
as `negative_area / (positive_area + negative_area)`, using a scaled
calculation to avoid overflow. It represents the negative share of
absolute sampled signal area, not a recovered-mass estimate. The warning
retains the total clipped-point count and adds the largest per-curve
negative share with its current bake row; ties report the first row.
Since recipes may bake training data during
[`prep()`](https://recipes.tidymodels.org/reference/prep.html), this
warning can also occur during preparation. No clipping diagnostics are
emitted when `normalize_to_mass = FALSE`.

## See also

Other sec-detectors:
[`step_sec_dad()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dad.md),
[`step_sec_dls()`](https://jameshwade.github.io/measure.sec/reference/step_sec_dls.md),
[`step_sec_intrinsic_visc()`](https://jameshwade.github.io/measure.sec/reference/step_sec_intrinsic_visc.md),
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

# One polystyrene sample
run <- subset(sec_triple_detect, sample_id == "PS-100K")

result <- recipe(ri_signal + elution_time ~ sample_id, data = run) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_sec_baseline(measures = "ri") |>
  step_sec_ri(measures = "ri", dn_dc = 0.185) |>
  step_sec_concentration(
    measures = "ri",
    detector = "ri",
    injection_volume = 100, # uL
    sample_concentration = 2.0, # mg/mL
    flow_rate = 1.0 # mL/min
  ) |>
  prep() |>
  bake(new_data = NULL)
#> Warning: Negative detector values were excluded during mass normalization.
#> ℹ 1311 of 2001 signal points (65.5%) were set to zero.
#> ℹ Column "ri": maximum negative share of absolute sampled signal area was 7.5%
#>   in row 1.

# The highest concentration in the peak, in mg/mL
max(result$ri[[1]]$value)
#> [1] 0.5661532
```
