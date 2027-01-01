# Band Broadening Correction for SEC

`step_sec_band_broadening()` creates a *specification* of a recipe step
that corrects for axial dispersion (band broadening) in SEC
chromatograms. This improves the accuracy of molecular weight
distribution measurements.

## Usage

``` r
step_sec_band_broadening(
  recipe,
  measures = NULL,
  method = c("tung", "emg"),
  sigma = NULL,
  calibration_peak = NULL,
  tau = NULL,
  iterations = 1,
  damping = 1,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_band_broadening")
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of measure column names to process. If `NULL`, all
  measure columns will be processed.

- method:

  Correction method. One of:

  - `"tung"` (default): Tung's linear correction

  - `"emg"`: Exponentially Modified Gaussian deconvolution

- sigma:

  Spreading parameter (standard deviation of the instrumental broadening
  function) in the same units as the location axis (typically minutes or
  mL). If `NULL`, must provide `calibration_peak`.

- calibration_peak:

  A `measure_tbl` or data frame with `location` and `value` columns
  representing a narrow standard peak used to estimate sigma.

- tau:

  Exponential time constant for EMG method. If `NULL` with EMG method,
  estimated from `calibration_peak`.

- iterations:

  Number of passes. Default is 1. Further passes remove the error left
  by the first one, and add noise. See Details.

- damping:

  Fraction of the correction to apply in each pass, above 0 and up to 1.
  Default is 1, the full correction.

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

Band broadening in SEC occurs due to:

- Axial diffusion during elution

- Non-ideal column packing

- Extra-column volume (tubing, connections, detector cell)

This causes:

- Artificially broadened peaks

- Underestimated Mn (number-average MW)

- Overestimated dispersity (Mw/Mn)

The observed chromatogram F(V) is related to the true distribution W(V)
by: \$\$F(V) = \int W(V') G(V - V') dV'\$\$

where G is the spreading function.

**Tung's Method** (default):

G is a Gaussian with standard deviation sigma. Tung's linear correction
keeps the first two terms of the expansion of this integral: \$\$W(V)
\approx F(V) - \frac{\sigma^2}{2} \frac{d^2 F(V)}{dV^2}\$\$

A second derivative taken from neighboring readings is mostly noise. The
step finds the same term by broadening the observed chromatogram again.
With \\D = F - G \* F\\, the part that broadening takes away, where
\\\*\\ is convolution: \$\$-\frac{\sigma^2}{2} \frac{d^2 F}{dV^2}
\approx D + \frac{1}{2}(D - G \* D)\$\$

This removes exactly \\\sigma^2\\ from the peak variance. The peak shape
is approximate, and the approximation is good when sigma is small
compared with the peak width.

With `iterations > 1`, each further pass broadens the current estimate
with G, compares it with the observed chromatogram and adds the
difference. The estimate then approaches the signal that G would broaden
into the observed one, and the peak variance stays correct. `damping`
below 1 applies only part of the correction: after `n` passes,
`1 - (1 - damping)^n` of the variance has been removed.

**EMG Method**:

G is an Exponentially Modified Gaussian, which also describes tailing.
One pass moves the peak back by tau and removes \\\sigma^2 + \tau^2\\
from its variance. It adds all of \\D - G \* D\\ instead of half,
because a tail shifts the peak as well as widening it. Further passes
work as they do for Tung's method.

**Noise**:

Every pass adds noise, so use the fewest that change the result. Noise
grows at most `1 + damping * (iterations + 0.5)` times with Tung's
method and `1 + damping * (iterations + 1)` times with the EMG method.
With default settings that is 2.5 and 3 times.

**Sigma Determination**:

The spreading parameter sigma should be determined from a narrow
molecular weight standard (e.g., polystyrene with PDI \< 1.05). Use
[`estimate_sigma()`](https://jameshwade.github.io/measure.sec/reference/estimate_sigma.md)
to calculate sigma from such a standard.

## Note

- Correction is applied to the signal, not to molecular weight values

- Large corrections (\> 50% change in peak width) may indicate
  unreliable sigma or poor chromatographic conditions

- This step preserves the area under the curve (mass conservation)

## References

Tung, L. H. (1966). Method of calculating molecular weight distribution
function from gel permeation chromatograms. Journal of Applied Polymer
Science, 10(3), 375-385.

## See also

[`estimate_sigma()`](https://jameshwade.github.io/measure.sec/reference/estimate_sigma.md)
for determining the spreading parameter

Other sec-chromatography:
[`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md),
[`step_sec_detector_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_broadening.md),
[`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md),
[`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md),
[`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md),
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md),
[`step_sec_mw_distribution()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_distribution.md),
[`step_sec_mw_fractions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_fractions.md),
[`step_sec_peaks_deconvolve()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_deconvolve.md),
[`step_sec_peaks_detect()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_detect.md),
[`step_sec_peaks_refine()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_refine.md)

## Examples

``` r
library(recipes)
library(measure)

# A chromatogram whose peak has a standard deviation of 0.30 mL
volume <- seq(8, 12, by = 0.02)
run <- data.frame(
  sample_id = "A",
  volume = volume,
  ri_signal = exp(-(volume - 10)^2 / (2 * 0.3^2))
)

rec <- recipe(ri_signal + volume ~ sample_id, data = run) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(volume),
    col_name = "ri"
  )

# Using a known sigma value
result <- rec |>
  step_sec_band_broadening(sigma = 0.1) |>
  prep() |>
  bake(new_data = NULL)

# The peak is narrower: sqrt(0.30^2 - 0.10^2) is 0.28
estimate_sigma(result$ri[[1]], method = "moments")$sigma
#> [1] 0.2828427

# Estimating sigma from a narrow standard
standard <- new_measure_tbl(
  location = volume,
  value = exp(-(volume - 10)^2 / (2 * 0.1^2))
)
rec |>
  step_sec_band_broadening(calibration_peak = standard) |>
  prep() |>
  bake(new_data = NULL)
#> ℹ Estimated spreading parameters from calibration peak:
#> • sigma = 0.1
#> • tau = NA
#> # A tibble: 1 × 3
#>   sample_id        ri volume     
#>   <chr>        <meas> <list>     
#> 1 A         [201 × 2] <dbl [201]>
```
