# Flow Marker Correction for SEC/GPC

`step_sec_flow_marker()` creates a *specification* of a recipe step that
detects a flow marker peak (typically toluene or other small molecule)
and applies a linear correction to align retention times/volumes across
runs.

## Usage

``` r
step_sec_flow_marker(
  recipe,
  measures = NULL,
  marker_range = NULL,
  target_volume = NULL,
  auto_detect = TRUE,
  min_peak_height = NULL,
  store_correction = TRUE,
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_flow_marker")
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of measure column names to correct. If `NULL`, uses
  all measure columns.

- marker_range:

  Numeric vector of length 2 specifying the expected elution range
  `c(min, max)` where the flow marker peak is expected. Required unless
  `auto_detect = TRUE` with `expected_volume` specified.

- target_volume:

  The target elution volume to align the flow marker to. If `NULL`
  (default), uses the first value of `marker_range`.

- auto_detect:

  Logical. If `TRUE` (default), finds the sharpest peak within
  `marker_range`. If `FALSE`, uses the largest signal within range.

- min_peak_height:

  Minimum peak height (in signal units) for a valid flow marker
  detection. Peaks below this threshold are ignored. Default is `NULL`
  (no minimum).

- store_correction:

  Logical. If `TRUE`, stores the correction factor as a column named
  `flow_marker_correction`. Default is `TRUE`.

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

Flow marker correction compensates for small variations in flow rate
between runs. A flow marker is a small molecule (often toluene) that
elutes near the total permeation volume and provides a reference point
for alignment.

**Correction Algorithm:**

1.  Find the flow marker peak within `marker_range`

2.  Calculate the shift: `correction = observed_volume - target_volume`

3.  Apply linear correction:
    `corrected_volume = original_volume - correction`

**Auto-Detection:**

When `auto_detect = TRUE`, the step looks for the sharpest upward peak
in the range that stands clear of the noise. It judges sharpness from
parabolas fitted to windows of several widths, and compares it with the
scatter over the whole trace. The tail of a polymer peak or a broad hump
can therefore be taller than the marker. The marker position is
interpolated between readings.

If no peak stands clear of the noise, the step warns and leaves that
sample uncorrected.

The marker must be a positive peak. For a negative one use
`auto_detect = FALSE`, which takes the largest signal in either
direction. Spikes of one reading are ignored, but longer ones can be
mistaken for the marker.

**Prerequisites:**

- Should be applied before calibration and MW calculations

- Best applied after baseline correction

## Examples

``` r
library(recipes)
library(measure)

# The same sample in two runs. The marker elutes at 18.5 mL, and everything is
# 0.1 mL late in the second run
volume <- seq(8, 20, by = 0.02)
signal <- function(shift) {
  exp(-(volume - 13 - shift)^2 / (2 * 0.5^2)) +
    0.3 * exp(-(volume - 18.5 - shift)^2 / (2 * 0.08^2))
}
runs <- data.frame(
  sample_id = rep(c("run 1", "run 2"), each = length(volume)),
  volume = rep(volume, 2),
  ri_signal = c(signal(0), signal(0.1))
)

result <- recipe(ri_signal + volume ~ sample_id, data = runs) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(volume),
    col_name = "ri"
  ) |>
  step_sec_flow_marker(
    marker_range = c(18, 19),
    target_volume = 18.5
  ) |>
  prep() |>
  bake(new_data = NULL)

# The correction in mL, and the position of the polymer peak after it
result$flow_marker_correction
#> [1] 0.0 0.1
vapply(
  result$ri,
  function(x) x$location[which.max(x$value)],
  numeric(1)
)
#> [1] 13 13
```
