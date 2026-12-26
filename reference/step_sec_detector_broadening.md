# Match peak broadening between detectors

`step_sec_detector_broadening()` creates a *specification* of a recipe
step that broadens the sharper detector signals until all detectors have
the same peak width. Cells and tubing broaden a peak differently, and a
ratio of two signals with different widths is wrong across the peak even
when its position is right.

## Usage

``` r
step_sec_detector_broadening(
  recipe,
  reference = "ri",
  broadening,
  elution_units = "mL",
  flow_rate = NULL,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_detector_broadening")
)
```

## Arguments

- recipe:

  A recipe object.

- reference:

  Name of the detector that `broadening` refers to.

- broadening:

  Named vector, by column, with the extra Gaussian standard deviation of
  each detector over the reference in mL. A negative value means that
  the detector is sharper than the reference. Use the `broadening`
  element of
  [`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md).

- elution_units, flow_rate:

  Units of the elution axis and the flow rate in mL/min, as in
  [`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md).

- role:

  Not used by this step.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

## Value

An updated recipe with the new step added.

## Details

Every signal is blurred to the width of the broadest detector. Nothing
is sharpened, so noise does not grow and peak areas are kept. The
separation loses the little resolution that the broadest detector had
already lost. Use
[`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md)
for broadening on the column itself.

Averages such as Mw hardly change. Slice results do, above all for
narrow samples: in a simulated sample with a dispersity of 1.02 and
widths of 0.03 to 0.07 mL, the Mark-Houwink exponent came out as 0.23
without matching and 0.70, the true value, with it.

Apply this step after
[`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md).

## See also

[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md)

Other sec-chromatography:
[`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md),
[`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md),
[`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md),
[`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md),
[`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md),
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md),
[`step_sec_mw_distribution()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_distribution.md),
[`step_sec_mw_fractions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_fractions.md),
[`step_sec_peaks_deconvolve()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_deconvolve.md),
[`step_sec_peaks_detect()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_detect.md),
[`step_sec_peaks_refine()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_refine.md)
