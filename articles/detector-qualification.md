# Qualify SEC detector units, delays and clipped signal

This guide checks fixed synthetic software contracts for detector
conversion, mass normalization, delay correction, missing samples and
serialization. It does not establish detector calibration, actual flow
accuracy, sample recovery, baseline suitability or instrument
performance. Every declared value below is for software qualification,
not a recommended method setting. The [last
section](#compare-with-measured-proteins) compares one detector route
with measured proteins of known molecular weight.

## Check signed RI conversion before normalization

`instrument_constant` is a positive conversion gain: multiplying the
recorded signal by it gives the calibrated refractive-index difference.
Dividing that difference by `dn_dc` in mL/g gives concentration in g/mL.
A negative increment can therefore turn a negative RI response into
positive concentration without taking the absolute value of the detector
trace.

The [Brookhaven BI-DNDC
manual](https://www.brookhaveninstruments.com/wp-content/uploads/2023/08/BI-DNDC-Manual-Static-Mode.pdf)
describes negative refractive-index increments. The [Wyatt application
note](https://www.wyatt.com/library/application-notes/determination-of-dn-dc.html)
explains why the appropriate value depends on the solute, solvent,
temperature and wavelength. The values below are synthetic declarations.

``` r

time_min <- c(0, 1, 2, 4)
concentration_g_ml <- c(0, 0.001, 0.002, 0)
gain <- 2
input <- tibble::tibble(
  sample_id = c("positive increment", "negative increment"),
  dn_dc = c(0.2, -0.2)
)
input$ri <- new_measure_list(lapply(input$dn_dc, function(increment) {
  new_measure_tbl(time_min, concentration_g_ml * increment / gain)
}))

ri_recipe <- recipe(~., data = input) |>
  step_sec_ri(
    measures = "ri", dn_dc_column = "dn_dc",
    instrument_constant = gain, output_col = "concentration"
  )
ri_result <- bake(prep(ri_recipe, training = input), new_data = NULL)
stopifnot(
  identical(ri_result$ri, input$ri),
  identical(attr(ri_result$concentration, "sec_concentration_unit", exact = TRUE),
            "g/mL")
)
for (row in seq_len(nrow(input))) {
  stopifnot(max(abs(ri_result$concentration[[row]]$value -
                    concentration_g_ml)) < 1e-14)
}
```

This absolute RI check runs before injected-mass normalization, which
could otherwise cancel a constant gain error. The two rows recover the
declared concentration with both positive and negative `dn_dc` values.
No absolute value is applied to the recorded signal.

## Declare the raw elution axis and concentration units

`elution_units` describes the existing numeric `location` coordinates.
It accepts exactly `"min"`, `"s"`, `"mL"` or `"uL"`; coordinates stay
unchanged. Flow is in mL/min. The concentration step multiplies the
sampled raw-axis area by the corresponding mL-per-axis-unit factor:

| `elution_units` | mL per raw axis unit | Example coordinate from 1 min at 0.5 mL/min |
|:---|:---|---:|
| `"min"` | flow rate | 1 min |
| `"s"` | flow rate / 60 | 60 s |
| `"mL"` | 1 | 0.5 mL |
| `"uL"` | 0.001 | 500 uL |

The table and checks below apply all four declarations to the same fixed
2 mg trace and request both output concentration units. The location
vectors are constructed from the fixed minute values using the declared
coordinate scale; the step itself does not rewrite them.

``` r

axis_per_minute <- c(min = 1, s = 60, mL = 0.5, uL = 500)
mL_per_axis_unit <- c(min = 0.5, s = 0.5 / 60, mL = 1, uL = 0.001)
flow_ml_min <- 0.5
injected_mass_mg <- 2
output_units <- c("mg/mL", "g/mL")

mass_checks <- list()
index <- 0L
for (axis_unit in names(axis_per_minute)) {
  raw_location <- time_min * axis_per_minute[[axis_unit]]
  for (concentration_unit in output_units) {
    measure_data <- data.frame(case_id = "known-2-mg")
    measure_data$signal <- new_measure_list(list(
      new_measure_tbl(raw_location, concentration_g_ml)
    ))
    mass_recipe <- recipe(~., data = measure_data) |>
      step_sec_concentration(
        measures = "signal",
        injection_mass = injected_mass_mg,
        flow_rate = flow_ml_min,
        concentration_units = concentration_unit,
        elution_units = axis_unit,
        id = paste("guide_mass", axis_unit, gsub("/", "_", concentration_unit),
                   sep = "_")
      )
    mass_result <- bake(
      prep(mass_recipe, training = measure_data),
      new_data = measure_data
    )
    curve <- mass_result$signal[[1]]
    unit_tag <- attr(mass_result$signal, "sec_concentration_unit", exact = TRUE)
    values_mg_ml <- curve$value
    if (identical(concentration_unit, "g/mL")) {
      values_mg_ml <- values_mg_ml * 1000
    }
    trapezoid_area <- sum(abs(diff(curve$location)) *
      (head(values_mg_ml, -1) + tail(values_mg_ml, -1)) / 2)
    recovered_mass_mg <- trapezoid_area * mL_per_axis_unit[[axis_unit]]
    expected_values <- if (identical(concentration_unit, "mg/mL")) {
      concentration_g_ml * 1000
    } else {
      concentration_g_ml
    }
    stopifnot(
      identical(as.numeric(curve$location), raw_location),
      identical(unit_tag, concentration_unit),
      isTRUE(all.equal(curve$value, expected_values, tolerance = 1e-12,
                       check.attributes = FALSE)),
      abs(recovered_mass_mg - injected_mass_mg) < 1e-12
    )
    index <- index + 1L
    mass_checks[[index]] <- data.frame(
      elution_units = axis_unit,
      concentration_unit = concentration_unit,
      recovered_mass_mg = recovered_mass_mg
    )
  }
}
mass_table <- dplyr::bind_rows(mass_checks)
knitr::kable(mass_table, digits = 8)
```

| elution_units | concentration_unit | recovered_mass_mg |
|:--------------|:-------------------|------------------:|
| min           | mg/mL              |                 2 |
| min           | g/mL               |                 2 |
| s             | mg/mL              |                 2 |
| s             | g/mL               |                 2 |
| mL            | mg/mL              |                 2 |
| mL            | g/mL               |                 2 |
| uL            | mg/mL              |                 2 |
| uL            | g/mL               |                 2 |

The recovered mass is recomputed from the baked curve in the requested
units and the declared mL-per-axis-unit factor. The exact coordinate
checks confirm that the processing step left each raw axis as supplied.
[`measure_record()`](https://jameshwade.github.io/measure/reference/measure_record.html)
stores an axis declaration separately; pass that knowledge explicitly as
`elution_units` when building this recipe.

## Check positive and negative delay direction

`delay_times` is always expressed in minutes and `delay_volumes` in mL,
independent of the raw axis. The recipe uses flow to convert between
those declarations and the axis. The correction is
`corrected(x) = target(x + delta)` after conversion to the raw axis. A
positive delay means the target detector reads the signal later, so the
correction samples a larger target coordinate. A negative delay means
the target reads it earlier and samples a smaller coordinate.
Interpolation leaves coordinates fixed and returns `NA` outside the
target’s supported range.

``` r

make_delay_input <- function(location, reference_values, target_values,
                             tag = "mg/mL") {
  result <- data.frame(sample_id = "synthetic-delay")
  result$reference <- new_measure_list(list(
    new_measure_tbl(location, reference_values)
  ))
  result$target <- new_measure_list(list(
    new_measure_tbl(location, target_values)
  ))
  attr(result$target, "sec_concentration_unit") <- tag
  result
}

delay_fit <- function(data, delay_value, declaration = "time",
                      method = "interpolate", flow_rate = 0.5) {
  delay_recipe <- recipe(~., data = data)
  arguments <- list(
    recipe = delay_recipe,
    reference = "reference",
    targets = "target",
    flow_rate = flow_rate,
    method = method,
    elution_units = "min",
    id = paste0("guide_delay_", if (delay_value < 0) "negative" else "positive")
  )
  if (identical(declaration, "time")) {
    arguments$delay_times <- c(target = delay_value)
  } else {
    arguments$delay_volumes <- c(target = delay_value)
  }
  do.call(step_sec_detector_delay, arguments)
}

delay_location <- 0:5
reference_late <- c(0, 1, 0, 0, 0, 0)
target_late <- c(0, 0, 1, 0, 0, 0)
positive_data <- make_delay_input(delay_location, reference_late, target_late)
positive_recipe <- delay_fit(positive_data, delay_value = 1, declaration = "time")
positive_prepared <- prep(positive_recipe, training = positive_data)
serialized_prepared <- unserialize(serialize(positive_prepared, NULL))
positive_result <- bake(serialized_prepared, new_data = positive_data)
positive_curve <- positive_result$target[[1]]
stopifnot(
  identical(as.numeric(positive_curve$location), as.numeric(delay_location)),
  identical(positive_curve$value[1:5], reference_late[1:5]),
  is.na(positive_curve$value[6]),
  identical(attr(positive_result$target, "sec_concentration_unit", exact = TRUE),
            "mg/mL")
)

reference_early <- c(0, 0, 1, 0, 0, 0)
target_early <- c(0, 1, 0, 0, 0, 0)
negative_data <- make_delay_input(delay_location, reference_early, target_early)
negative_result <- bake(
  prep(
    delay_fit(negative_data, delay_value = -0.5, declaration = "volume"),
    training = negative_data
  ),
  new_data = negative_data
)
negative_curve <- negative_result$target[[1]]
stopifnot(
  is.na(negative_curve$value[1]),
  identical(negative_curve$value[2:6], reference_early[2:6]),
  identical(as.numeric(negative_curve$location), as.numeric(delay_location))
)
knitr::kable(data.frame(
  declaration = c("delay_times = 1 min", "delay_volumes = -0.5 mL"),
  interpretation = c("target arrives late", "target arrives early"),
  aligned_points = c(5L, 5L)
))
```

| declaration             | interpretation       | aligned_points |
|:------------------------|:---------------------|---------------:|
| delay_times = 1 min     | target arrives late  |              5 |
| delay_volumes = -0.5 mL | target arrives early |              5 |

``` r

delay_plot <- dplyr::bind_rows(
  tibble::tibble(
    case = "Target is 1 min late",
    trace = "Reference",
    location = delay_location,
    value = reference_late
  ),
  tibble::tibble(
    case = "Target is 1 min late",
    trace = "Target before correction",
    location = delay_location,
    value = target_late
  ),
  tibble::tibble(
    case = "Target is 1 min late",
    trace = "Target after correction",
    location = positive_curve$location,
    value = positive_curve$value
  ),
  tibble::tibble(
    case = "Target is 1 min early",
    trace = "Reference",
    location = delay_location,
    value = reference_early
  ),
  tibble::tibble(
    case = "Target is 1 min early",
    trace = "Target before correction",
    location = delay_location,
    value = target_early
  ),
  tibble::tibble(
    case = "Target is 1 min early",
    trace = "Target after correction",
    location = negative_curve$location,
    value = negative_curve$value
  )
)

ggplot2::ggplot(
  delay_plot,
  ggplot2::aes(location, value, colour = trace, linetype = trace)
) +
  ggplot2::geom_line(linewidth = 0.7, na.rm = TRUE) +
  ggplot2::geom_point(size = 1.5, na.rm = TRUE) +
  ggplot2::facet_wrap(~case, nrow = 1) +
  ggplot2::scale_colour_manual(values = c(
    "Reference" = "#4A90A4",
    "Target before correction" = "#E8751A",
    "Target after correction" = "#A23B72"
  )) +
  ggplot2::labs(
    x = "Elution time (min)",
    y = "Synthetic signal value",
    colour = NULL,
    linetype = NULL
  ) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")
```

![Faceted line chart of synthetic signal value versus elution time in
minutes for a target detector that is 1 minute late and one declared 0.5
mL early at a flow rate of 0.5 mL/min, equivalent to 1 minute early.
Each panel shows the reference, target before correction, and target
after correction. The corrected traces move in opposite directions to
align with the reference; missing edge values are left
unconnected.](detector-qualification_files/figure-html/delay-direction-plot-1.png)

Synthetic reference and target signals before and after applying
positive and negative detector delays. The early target has a declared
delay of -0.5 mL at 0.5 mL/min, equivalent to -1 minute. The corrected
target is sampled at the output coordinate plus the delay; unsupported
edges remain missing.

The positive-direction recipe was serialized after preparation,
restored, then baked against a current dataset. Its target column
retained the synthetic `mg/mL` tag. Each baked row is processed from its
current values; the recipe does not cache a prior bake result.

### Which bundled trace should I use?

In `sec_raw_multidetector`, UV is declared 0.08 mL **before** RI and
MALS 0.18 mL **after** RI. To construct a target that arrives later by Δ
minutes, the generator shifts the input times forward: the target at
time *t* takes its value from the source at *t − Δ*. To align that
target, the recipe reads it at *t + Δ*. Divide the signed volume in mL
by the flow in mL/min to obtain Δ.

`sec_triple_detect` follows the same convention, with UV 0.05 mL before
RI and MALS 0.15 mL after RI. Its MALS signal also depends on the
molecular weight in each slice, so in a broad sample the MALS maximum
comes earlier than the delay alone would put it. Both datasets include
noise. For these reasons the distance between two maxima need not equal
the declared delay. The [triple-detection
tutorial](https://jameshwade.github.io/measure.sec/articles/tutorial-triple-detection.md)
shows the distinction on a recorded synthetic run.

## Index shifting and interpolation

`method = "shift"` uses one integer number of points, rounded to the
nearest sample with R’s ties-to-even rule. A nonzero index shift
requires a uniform grid; a zero shift is an exact no-op on irregular
coordinates. For an irregular grid, use `method = "interpolate"` to
evaluate the target at `x + delta`. Internal missing samples propagate
through adjacent interpolation intervals; they are not deleted and
bridged.

``` r

round_location <- 0:7
round_values <- seq_along(round_location)
rounding_results <- lapply(c(1.5, 2.5), function(delay_min) {
  data <- make_delay_input(
    round_location,
    reference_values = rep(0, length(round_location)),
    target_values = round_values
  )
  result <- bake(
    prep(delay_fit(data, delay_value = delay_min, method = "shift"),
         training = data),
    new_data = data
  )
  curve <- result$target[[1]]
  shift <- as.integer(round(delay_min))
  expected <- c(round_values[(shift + 1L):length(round_values)],
                rep(NA_real_, shift))
  stopifnot(identical(curve$value, expected))
  data.frame(
    delay_points = delay_min,
    ties_to_even_points = shift,
    first_output_value = curve$value[[1]]
  )
})
knitr::kable(dplyr::bind_rows(rounding_results))
```

| delay_points | ties_to_even_points | first_output_value |
|-------------:|--------------------:|-------------------:|
|          1.5 |                   2 |                  3 |
|          2.5 |                   2 |                  3 |

``` r

irregular_location <- c(0, 1, 3, 6)
irregular_values <- c(0, 1, NA_real_, 4)
irregular_data <- make_delay_input(
  irregular_location,
  reference_values = c(10, 11, 13, 16),
  target_values = irregular_values
)
irregular_recipe <- recipe(~., data = irregular_data) |>
  step_sec_detector_delay(
    reference = "reference",
    targets = "target",
    delay_times = c(target = 0.5),
    flow_rate = 0.5,
    method = "interpolate",
    elution_units = "min",
    id = "guide_irregular_interpolation"
  )
irregular_result <- bake(
  prep(irregular_recipe, training = irregular_data),
  new_data = irregular_data
)
irregular_curve <- irregular_result$target[[1]]
stopifnot(
  identical(as.numeric(irregular_curve$location), irregular_location),
  isTRUE(all.equal(irregular_curve$value[[1]], 0.5, tolerance = 1e-14)),
  all(is.na(irregular_curve$value[2:4]))
)

zero_recipe <- recipe(~., data = irregular_data) |>
  step_sec_detector_delay(
    reference = "reference",
    targets = "target",
    delay_times = c(target = 0),
    flow_rate = 0.5,
    method = "shift",
    elution_units = "min",
    id = "guide_irregular_zero_shift"
  )
zero_result <- bake(
  prep(zero_recipe, training = irregular_data),
  new_data = irregular_data
)
stopifnot(identical(zero_result$target[[1]]$value, irregular_values))

irregular_index_error <- tryCatch(
  bake(
    prep(
      delay_fit(irregular_data, delay_value = 1, method = "shift"),
      training = irregular_data
    ),
    new_data = irregular_data
  ),
  error = identity
)
stopifnot(inherits(irregular_index_error, "error"))

shared_grid <- make_delay_input(c(0, 1, 2), c(10, 11, 12), c(0, 1, 0))
mismatch_grid <- make_delay_input(c(0, 1, 2), c(10, 11, 12), c(0, 1, 0))
mismatch_grid$target[[1]]$location <- c(0, 1.01, 2)
mismatch_error <- tryCatch(
  bake(
    prep(delay_fit(shared_grid, delay_value = 0.5), training = shared_grid),
    new_data = mismatch_grid
  ),
  error = identity
)
stopifnot(inherits(mismatch_error, "error"))
knitr::kable(data.frame(
  location = irregular_curve$location,
  original_target = irregular_values,
  corrected_target = irregular_curve$value
))
```

| location | original_target | corrected_target |
|---------:|----------------:|-----------------:|
|        0 |               0 |              0.5 |
|        1 |               1 |               NA |
|        3 |              NA |               NA |
|        6 |               4 |               NA |

Reference and target must share the same exact numeric grid on every
current bake row. This step aligns detector signals already sampled on
one grid; it does not resample between separate reference and target
grids.

## When alignment leaves no readings at one end

This synthetic run has 201 readings from 9 to 11 minutes. The reference
peak arrives at 10 minutes and the target peak at 10.15. At 1 mL/min,
correcting a +0.15 mL delay moves the target peak back by 0.15 minutes.
It also leaves the last 15 target values missing. That includes all 10
readings in the default right baseline region.

``` r

time <- seq(9, 11, by = 0.01)
background <- 0.10 + 0.05 * (time - 9)
peak <- function(center) exp(-0.5 * ((time - center) / 0.09)^2)
run <- make_delay_input(time, peak(10), background + peak(10.15))
```

Both ends of the **recorded** target trace contain background and are
clear of the peak. Fit the baseline there, then align the corrected
signal. In the reverse order,
[`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md)
reports that the right edge has no finite readings
(`measure_sec_baseline_support`).

``` r

process <- recipe(~., data = run) |>
  step_sec_baseline(measures = "target", method = "linear") |>
  step_sec_detector_delay(
    reference = "reference", targets = "target",
    delay_volumes = c(target = 0.15), flow_rate = 1,
    method = "interpolate", elution_units = "min"
  )
aligned <- bake(prep(process, training = run), new_data = run)$target[[1]]
```

![Two traces plotted against time from 9 to 11 minutes. The recorded
target sits on a rising background and peaks at 10.15 minutes. The
corrected target sits near zero, peaks at 10 minutes, and ends at 10.85
minutes; the shaded tail has no corrected
values.](detector-qualification_files/figure-html/baseline-delay-plot-1.png)

The corrected target peak aligns with the reference at 10 minutes.
Shading marks the 15 output times with no target reading after
alignment.

## Inspect clipping on the current bake rows

Mass normalization sets negative sampled values to zero. Its typed
warning has an `elution_units` field, and the diagnostic areas use the
incoming signal units multiplied by that raw axis unit. These areas are
not automatically signal-minutes on a seconds or volume axis. The
example captures the condition from the current bake rather than
retaining the training-time warning.

``` r

first_interval_min <- c(0.1, 1, 9)
clipping_input <- tibble::tibble(first_interval_min = first_interval_min)
clipping_input$ri <- new_measure_list(lapply(first_interval_min, function(first) {
  new_measure_tbl(c(0, first, 10), c(-1, 1, 1))
}))
clipping_recipe <- recipe(~., data = clipping_input) |>
  step_sec_concentration(
    measures = "ri", injection_mass = 1, flow_rate = 0.5,
    elution_units = "min", id = "guide_clipping_min"
  )
trained_clipping <- withCallingHandlers(
  prep(clipping_recipe, training = clipping_input),
  measure_sec_negative_signal_clipped = function(condition) {
    invokeRestart("muffleWarning")
  }
)
current_clipping <- new.env(parent = emptyenv())
clipped_result <- withCallingHandlers(
  bake(trained_clipping, new_data = clipping_input),
  measure_sec_negative_signal_clipped = function(condition) {
    current_clipping$condition <- condition
    invokeRestart("muffleWarning")
  }
)
clip_condition <- current_clipping$condition
diagnostics <- clip_condition$diagnostics
diagnostics$first_interval_min <- first_interval_min[diagnostics$row]
stopifnot(
  identical(clip_condition$column, "ri"),
  identical(clip_condition$elution_units, "min"),
  nrow(diagnostics) == nrow(clipped_result),
  max(abs(diagnostics$excluded_fraction - c(0.005, 0.05, 0.45))) < 1e-14
)
knitr::kable(diagnostics, digits = 4)
```

| row | negative_points | points | positive_area | negative_area | excluded_fraction | first_interval_min |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 3 | 9.95 | 0.05 | 0.005 | 0.1 |
| 2 | 1 | 3 | 9.50 | 0.50 | 0.050 | 1.0 |
| 3 | 1 | 3 | 5.50 | 4.50 | 0.450 | 9.0 |

`positive_area` is the trapezoidal area of the samplewise positive part,
and `negative_area` is the same calculation on the magnitudes of
negative samples. `excluded_fraction` is
`negative_area / (positive_area + negative_area)`: the negative share of
**absolute sampled signal area**. It is not an estimate of lost or
recovered mass, nor an exact integration of zero crossings between
samples.

``` r

ggplot2::ggplot(diagnostics, ggplot2::aes(
  x = factor(first_interval_min, levels = first_interval_min),
  y = 100 * excluded_fraction
)) +
  ggplot2::geom_col(fill = "#4A90A4", width = 0.65) +
  ggplot2::geom_hline(yintercept = 100 / 3, linetype = "dashed", colour = "grey45") +
  ggplot2::scale_y_continuous(limits = c(0, 50), expand = c(0, 0)) +
  ggplot2::labs(
    x = "First sampling interval (min)",
    y = "Negative share of absolute sampled signal area (%)",
    caption = "Dashed line: negative-point percentage, 33.3% for all three curves."
  ) +
  ggplot2::theme_minimal(base_size = 11)
```

![Bar chart of negative share of absolute sampled signal area versus
first sampling interval in minutes. The shares are 0.5%, 5%, and 45% at
intervals of 0.1, 1, and 9 minutes, although each curve has one negative
point out of three. A dashed horizontal line marks the common
negative-point share of
33.3%.](detector-qualification_files/figure-html/clipping-figure-1.png)

Negative share of absolute sampled signal area for three curves with one
negative point each. Wider first intervals give the negative point more
trapezoidal area weight; the dashed line marks the constant
negative-point share.

The warning reports one diagnostic row per curve in the current bake,
including curves without negative points. Reordering curves changes row
positions; associate those positions with identifiers from the same
baked dataset. A high excluded share calls for investigating the input
and baseline; this guide defines no universal acceptance threshold.

The warning’s axis field can be checked with the same signed trace under
every supported declaration. Its raw areas scale with the declared
numeric axis, while `elution_units` identifies the unit used for those
areas.

``` r

capture_axis_diagnostic <- function(axis_unit) {
  scale <- axis_per_minute[[axis_unit]]
  data <- data.frame(sample_id = "signed")
  data$ri <- new_measure_list(list(
    new_measure_tbl(c(0, 1, 2) * scale, c(-1, 1, 1))
  ))
  recipe_to_prep <- recipe(~., data = data) |>
    step_sec_concentration(
      measures = "ri", injection_mass = 1, flow_rate = flow_ml_min,
      elution_units = axis_unit, id = paste0("guide_clip_", axis_unit)
    )
  prepared <- withCallingHandlers(
    prep(recipe_to_prep, training = data),
    measure_sec_negative_signal_clipped = function(condition) {
      invokeRestart("muffleWarning")
    }
  )
  captured <- new.env(parent = emptyenv())
  withCallingHandlers(
    bake(prepared, new_data = data),
    measure_sec_negative_signal_clipped = function(condition) {
      captured$condition <- condition
      invokeRestart("muffleWarning")
    }
  )
  condition <- captured$condition
  diagnostic <- condition$diagnostics[1, , drop = FALSE]
  data.frame(
    elution_units = condition$elution_units,
    positive_area = diagnostic$positive_area,
    negative_area = diagnostic$negative_area,
    excluded_fraction = diagnostic$excluded_fraction
  )
}
axis_diagnostics <- dplyr::bind_rows(lapply(
  names(axis_per_minute), capture_axis_diagnostic
))
stopifnot(identical(axis_diagnostics$elution_units, names(axis_per_minute)))
knitr::kable(axis_diagnostics, digits = 6)
```

| elution_units | positive_area | negative_area | excluded_fraction |
|:--------------|--------------:|--------------:|------------------:|
| min           |          1.50 |          0.50 |              0.25 |
| s             |         90.00 |         30.00 |              0.25 |
| mL            |          0.75 |          0.25 |              0.25 |
| uL            |        750.00 |        250.00 |              0.25 |

## Carry the current unit tag into downstream LALS

This synthetic chain normalizes RI concentration, aligns it to an LALS
reference with a one-minute delay, then lets
[`step_sec_lals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_lals.md)
infer the current concentration unit from the baked RI column. The
calibration and optical constants are fixed software inputs. The
expected output checks only this single-angle calculation; it is not
instrument calibration or multi-angle analysis.

``` r

lals_location <- 0:6
lals_input <- data.frame(sample_id = "synthetic-LALS")
lals_input$ri <- new_measure_list(list(new_measure_tbl(
  lals_location,
  0.0001 * (1 + lals_location)
)))
lals_input$lals <- new_measure_list(list(new_measure_tbl(
  lals_location,
  c(5e-7, 7.5e-7, 1e-6, 1.25e-6, 1.5e-6, 1.75e-6, 2e-6)
)))
lals_recipe <- recipe(~., data = lals_input) |>
  step_sec_concentration(
    measures = "ri", injection_mass = 1.2, flow_rate = 0.5,
    concentration_units = "mg/mL", elution_units = "min",
    id = "guide_lals_mass"
  ) |>
  step_sec_detector_delay(
    reference = "lals", targets = "ri", delay_times = c(ri = 1),
    flow_rate = 0.5, elution_units = "min", method = "interpolate",
    id = "guide_lals_delay"
  ) |>
  step_sec_lals(
    measures = "lals", concentration_col = "ri",
    optical_constant = 1e-7, calibration_constant = 2,
    min_signal = 0, id = "guide_lals"
  )
lals_result <- bake(
  prep(lals_recipe, training = lals_input),
  new_data = lals_input
)
concentration <- lals_result$ri[[1]]
scattering <- lals_result$lals[[1]]
mw <- lals_result$mw_lals[[1]]
stopifnot(
  identical(attr(lals_result$ri, "sec_concentration_unit", exact = TRUE),
            "mg/mL"),
  identical(as.numeric(concentration$location), as.numeric(lals_location)),
  identical(as.numeric(scattering$location), as.numeric(lals_location)),
  identical(scattering$value, lals_input$lals[[1]]$value),
  max(abs(mw$value[1:6] - 50000)) < 1e-8,
  is.na(mw$value[7])
)
knitr::kable(data.frame(
  time_min = lals_location,
  concentration_mg_ml = concentration$value,
  scattering = scattering$value,
  single_angle_mw = mw$value
), digits = 8)
```

| time_min | concentration_mg_ml | scattering | single_angle_mw |
|---------:|--------------------:|-----------:|----------------:|
|        0 |                 0.2 |   5.00e-07 |           50000 |
|        1 |                 0.3 |   7.50e-07 |           50000 |
|        2 |                 0.4 |   1.00e-06 |           50000 |
|        3 |                 0.5 |   1.25e-06 |           50000 |
|        4 |                 0.6 |   1.50e-06 |           50000 |
|        5 |                 0.7 |   1.75e-06 |           50000 |
|        6 |                  NA |   2.00e-06 |              NA |

The last molecular-weight point is `NA` because the positive delay
requests a target value beyond the supported RI range. The scattering
curve and location vectors remain unchanged, and the unit tag survives
the delay operation for the downstream LALS calculation.

## Compare with measured proteins

The checks above use synthetic signals. This one uses measured runs from
the [Small Angle Scattering Biological Data
Bank](https://www.sasbdb.org/), collected by [Graewert et
al. (2020)](https://doi.org/10.3390/cryst10110975) on one day with a
refractive index detector and a three-angle light scattering detector.

The BSA monomer calibrated the detectors through
[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md).
The other four proteins were then measured with those constants. Their
reference molecular weights follow from their amino acid sequences.

| Protein               | Reference (g/mol) | Measured Mw (g/mol) | Difference |
|-----------------------|-------------------|---------------------|------------|
| Carbonic anhydrase    | 29,113            | 29,606              | +1.7%      |
| BSA dimer             | 132,864           | 132,820             | −0.03%     |
| Alcohol dehydrogenase | 147,396           | 146,420             | −0.7%      |
| Apoferritin           | 479,448           | 486,122             | +1.4%      |

All four are within 5%, the accuracy [Folta-Stogniew and Williams
(1999)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2291588/) reported
for 14 proteins measured the same way. That limit and the calculation
were written down before the comparison was run. The steps gave no
warnings.

This supports molecular weights measured relative to a known protein, in
aqueous buffer, from 29 to 479 kDa, on one instrument. It does not test
detector constants taken from the manufacturer, broad polymers, organic
solvents, viscometers or the angular fit for large molecules. The [data,
script and full
record](https://github.com/JamesHWade/measure.sec/tree/main/tools/mals-reference)
are in the repository.
