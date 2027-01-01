# Broad Standard Calibration for SEC/GPC

`step_sec_broad_standard()` creates a *specification* of a recipe step
that fits a calibration curve using a polydisperse (broad) molecular
weight standard with known Mn and Mw values.

## Usage

``` r
step_sec_broad_standard(
  recipe,
  measures = NULL,
  broad_standard = NULL,
  known_mn = NULL,
  known_mw = NULL,
  fit_type = c("linear", "quadratic"),
  method = c("hamielec", "integral"),
  reference_mwd = NULL,
  integration_range = NULL,
  extrapolation = c("warn", "none"),
  output_col = "mw",
  log_output = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_broad_standard")
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of measure columns to apply calibration to. If
  `NULL`, uses all measure columns.

- broad_standard:

  A data frame containing the broad standard chromatogram:

  - `location` (or `time`, `volume`, `retention`, `elution_time`,
    `elution_volume`): Elution position

  - `value` (or `signal`, `response`, `intensity`, `ri`, `uv`): Detector
    response, with the baseline already corrected

- known_mn:

  Known number-average molecular weight (Mn) in Daltons.

- known_mw:

  Known weight-average molecular weight (Mw) in Daltons.

- fit_type:

  Type of calibration curve:

  - `"linear"` (default): log10(M) = C1 + C2\*V (classic Hamielec)

  - `"quadratic"`: log10(M) = C1 + C2*V + C3*V^2. Requires
    `method = "integral"`

- method:

  Calibration method:

  - `"hamielec"` (default): Optimize to match Mn and Mw

  - `"integral"`: Use cumulative MWD matching (requires `reference_mwd`)

- reference_mwd:

  Optional data frame for integral method containing the known
  cumulative molecular weight distribution of the broad standard:

  - `mw`: Molecular weight values (Daltons)

  - `cumulative`: Cumulative weight fraction (0 to 1)

  Required when `method = "integral"`. Can be obtained from the
  standard's certificate of analysis or determined by light
  scattering/viscometry.

- integration_range:

  Optional numeric vector `c(min, max)` specifying the elution range to
  use for the broad standard. If `NULL` (the default), uses the whole
  peak, down to the baseline noise. See **Range of the broad standard**.

- extrapolation:

  How to handle data outside the calibration range:

  - `"warn"` (default): Extrapolate but warn

  - `"none"`: Return NA for out-of-range values

- output_col:

  Name for the output molecular weight column. Default is `"mw"`. The
  step stops with an error if the data already have a column with this
  name.

- log_output:

  Logical. If `TRUE` (default), output column contains log10(MW). If
  `FALSE`, output contains MW in Daltons.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

## Value

An updated recipe with the new step added.

## Details

This step implements broad standard calibration methods for SEC/GPC,
which use a single polydisperse standard with known molecular weight
averages instead of multiple narrow standards.

**Hamielec Method:**

Based on Balke, Hamielec, LeClair, and Pearce (1969). It assumes a
linear calibration relationship:

\$\$\log\_{10}(M) = C_1 + C_2 \cdot V\$\$

The algorithm simultaneously optimizes coefficients C1 and C2 using
Nelder-Mead optimization to minimize the squared relative errors between
calculated and known Mn and Mw values. Both methods assume that
molecular weight falls as elution volume rises, so C2 is always
negative.

Two averages can fix two coefficients. A quadratic curve has three, so
many different curves would match Mn and Mw equally well, and this
combination is an error.

**Integral/Cumulative Match Method:**

The integral method matches the entire cumulative MWD shape rather than
just Mn and Mw. This requires a reference cumulative distribution
(`reference_mwd`) typically obtained from the standard's certificate or
measured by light scattering/viscometry. The algorithm optimizes
calibration coefficients to minimize the sum of squared differences
between the calculated and reference cumulative distributions.

The integral method uses the supplied cumulative distribution, while the
Hamielec method matches Mn and Mw. Choose integral matching when a
reference distribution is available and appropriate for the standard. It
is the only method here that can fit a quadratic curve.

**Range of the broad standard:**

The known averages describe the whole polymer, so the range must hold
all of it. If the tails are cut off, the fitted line tilts to make up
for them, and the calculated Mn and Mw still match. By default the range
is found as in
[`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md).

Correct the baseline of `broad_standard` first. Small offsets matter,
because they add area where molecular weight is highest and lowest. In
simulated standards with a dispersity of 2, an offset of 0.3% of the
peak height put molecular weights near the ends of the peak off by 25%
to 90%. Longer traces did worse. There is a warning when:

- the baseline beside the peak is more than 0.15% of the peak height
  from zero

- the signal reaches the end of the trace

- there is more than one peak. Set `integration_range` to leave out a
  solvent or marker peak

**When to Use Broad Standard Calibration:**

- QC labs running the same polymer type repeatedly

- When narrow standards aren't available for your polymer

- When you have a well-characterized in-house reference material

- Produces molecular weights relative to the supplied reference standard

**Limitations:**

- Results are only valid for polymers with similar hydrodynamic behavior

- Linear calibration may not fit well over very wide MW ranges

- Requires well-characterized broad standard (accurate Mn and Mw)

- Integral method requires full cumulative MWD data

## References

Balke, S.T., Hamielec, A.E., LeClair, B.P., and Pearce, S.L. (1969). Gel
permeation chromatography. *Industrial & Engineering Chemistry Product
Research and Development*, 8(1), 54-57.

## See also

Other sec-calibration:
[`load_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/load_sec_calibration.md),
[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md),
[`measure_sec_mals_normalize()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_mals_normalize.md),
[`save_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/save_sec_calibration.md),
[`sec_calibration_standards`](https://jameshwade.github.io/measure.sec/reference/sec_calibration_standards.md),
[`sec_pmma_standards`](https://jameshwade.github.io/measure.sec/reference/sec_pmma_standards.md),
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md),
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md),
[`step_sec_universal_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_universal_cal.md)

## Examples

``` r
if (FALSE) { # \dontrun{
library(recipes)
library(measure)

data(sec_triple_detect)

# Create broad standard chromatogram data
broad_std <- data.frame(
  time = seq(8, 22, by = 0.1),
  signal = dnorm(seq(8, 22, by = 0.1), mean = 15, sd = 1.5)
)

# Apply broad standard calibration
rec <- recipe(~., data = sec_triple_detect) |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_sec_baseline() |>
  step_sec_broad_standard(
    broad_standard = broad_std,
    known_mn = 50000,
    known_mw = 150000
  ) |>
  prep()

# Check calibration results
tidy(rec, number = 3)
} # }
```
