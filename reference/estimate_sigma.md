# Estimate Spreading Parameter from Narrow Standard

Estimates the instrumental spreading parameter (sigma) from a narrow
molecular weight standard peak. This sigma value can then be used in
[`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md)
to correct for band broadening.

## Usage

``` r
estimate_sigma(peak, method = c("gaussian", "fwhm", "moments"))
```

## Arguments

- peak:

  A `measure_tbl` or data frame with `location` and `value` columns
  representing a chromatographic peak from a narrow MW standard.

- method:

  Method for sigma estimation:

  - `"gaussian"` (default): Fit a Gaussian and extract sigma

  - `"fwhm"`: Calculate from full width at half maximum (sigma = FWHM /
    2.355)

  - `"moments"`: Calculate from second moment of the peak

## Value

A list with components:

- sigma:

  The estimated spreading parameter (Gaussian std dev)

- tau:

  Exponential tail parameter (for EMG model), NA if not applicable

- fwhm:

  Full width at half maximum

- asymmetry:

  Peak asymmetry factor (\> 1 indicates tailing)

- method:

  The method that gave `sigma`. This is `"fwhm"` when a Gaussian fit was
  requested but did not converge

## Details

The spreading parameter sigma represents the standard deviation of the
instrumental broadening function, assumed to be approximately Gaussian.

For best results, use a narrow polydispersity standard (PDI \< 1.05) run
under the same conditions as your samples.

**Method Details:**

- **gaussian**: Fits a Gaussian function to the peak using nonlinear
  least squares. Most accurate for symmetric peaks.

- **fwhm**: Uses the relationship sigma = FWHM / 2.355 for a Gaussian.
  Fast and robust but assumes symmetric peak.

- **moments**: Calculates sigma from the second central moment. Accounts
  for asymmetry but sensitive to baseline.

## Examples

``` r
library(recipes)
library(measure)

# A narrow standard whose peak has a standard deviation of 0.10 mL
volume <- seq(8, 12, by = 0.02)
standard <- new_measure_tbl(
  location = volume,
  value = exp(-(volume - 10)^2 / (2 * 0.1^2))
)

sigma_result <- estimate_sigma(standard)
sigma_result$sigma
#> [1] 0.1

# Use in band broadening correction
# A chromatogram whose peak has a standard deviation of 0.30 mL
run <- data.frame(
  sample_id = "A",
  volume = volume,
  ri_signal = exp(-(volume - 10)^2 / (2 * 0.3^2))
)

result <- recipe(ri_signal + volume ~ sample_id, data = run) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(volume),
    col_name = "ri"
  ) |>
  step_sec_band_broadening(sigma = sigma_result$sigma) |>
  prep() |>
  bake(new_data = NULL)

# The peak is narrower: sqrt(0.30^2 - 0.10^2) is 0.28
estimate_sigma(result$ri[[1]], method = "moments")$sigma
#> [1] 0.2828427
```
