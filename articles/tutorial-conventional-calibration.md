# Tutorial: Conventional Calibration from Raw Data

## What you’ll learn

This tutorial uses the package’s synthetic raw standards and
unknown-sample datasets to show how to process signals, fit and inspect
a conventional calibration, save it, and apply it to other samples. The
samples are made from known molecular weights, so you can check each
result.

## Prerequisites

- Basic R knowledge (data frames, pipes)
- Completed the [Getting
  Started](https://jameshwade.github.io/measure.sec/articles/getting-started.md)
  tutorial
- Understanding of what SEC/GPC does (separates polymers by size)

## Example workflow

The first part processes twelve synthetic polystyrene standards and
saves the fitted calibration. The second part applies that calibration
to six synthetic unknowns and compares the averages with the values they
were made from.

## Setup

``` r

library(measure)
#> Loading required package: recipes
#> Loading required package: dplyr
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
#> 
#> Attaching package: 'recipes'
#> The following object is masked from 'package:stats':
#> 
#>     step
library(measure.sec)
library(recipes)
library(dplyr)
library(tidyr)
library(ggplot2)
```

------------------------------------------------------------------------

## Build the calibration

### Load raw standard data

The package includes `sec_raw_standards`, a synthetic dataset with
twelve narrow polystyrene standards. Each trace is made from the peak
molecular weight (`mp`) and dispersity listed beside it. Column
broadening, noise, baseline drift and an injection artifact are then
added, to resemble a raw export.

``` r

data(sec_raw_standards)

# View the structure - this is raw detector output
glimpse(sec_raw_standards)
#> Rows: 129,612
#> Columns: 6
#> $ standard_name <chr> "PS-580", "PS-580", "PS-580", "PS-580", "PS-580", "PS-58…
#> $ mp            <dbl> 580, 580, 580, 580, 580, 580, 580, 580, 580, 580, 580, 5…
#> $ log_mp        <dbl> 2.763428, 2.763428, 2.763428, 2.763428, 2.763428, 2.7634…
#> $ dispersity    <dbl> 1.06, 1.06, 1.06, 1.06, 1.06, 1.06, 1.06, 1.06, 1.06, 1.…
#> $ time_min      <dbl> 4.0000, 4.0017, 4.0033, 4.0050, 4.0067, 4.0083, 4.0100, …
#> $ ri_mv         <dbl> 3.701, 4.695, 4.264, 3.720, 2.092, 3.448, 3.003, 3.847, …

# View the available standards
sec_raw_standards |>
  distinct(standard_name, mp, log_mp, dispersity) |>
  arrange(desc(mp)) |>
  print(n = 12)
#> # A tibble: 12 × 4
#>    standard_name     mp log_mp dispersity
#>    <chr>          <dbl>  <dbl>      <dbl>
#>  1 PS-930000     930000   5.97       1.02
#>  2 PS-495000     495000   5.69       1.02
#>  3 PS-270000     270000   5.43       1.01
#>  4 PS-135000     135000   5.13       1.01
#>  5 PS-67500       67500   4.83       1.02
#>  6 PS-33500       33500   4.53       1.02
#>  7 PS-19600       19600   4.29       1.02
#>  8 PS-9680         9680   3.99       1.02
#>  9 PS-5970         5970   3.78       1.02
#> 10 PS-2960         2960   3.47       1.03
#> 11 PS-1270         1270   3.10       1.04
#> 12 PS-580           580   2.76       1.06
```

``` r

sec_raw_standards |>
  filter(standard_name %in% c("PS-580", "PS-67500", "PS-930000")) |>
  arrange(standard_name, time_min) |>
  # Each trace has 10,801 readings. Every tenth is enough for a plot.
  slice(seq(1, n(), by = 10), .by = standard_name) |>
  ggplot(aes(time_min, ri_mv)) +
  geom_line(color = "#2E86AB", linewidth = 0.4) +
  facet_wrap(vars(standard_name), ncol = 1, scales = "free_y") +
  labs(
    x = "Elution time (min)",
    y = "RI signal (mV)"
  ) +
  theme_minimal(base_size = 11)
```

![Three-panel faceted line chart of synthetic raw RI signals for PS-580,
PS-67500, and PS-930000. Elution time in minutes is on the horizontal
axis and raw RI signal in millivolts is on the vertical axis. The named
standards' peaks occur at earlier times for higher molecular weights;
each panel uses a separate vertical
scale.](tutorial-conventional-calibration_files/figure-html/plot-raw-standards-1.png)

Three synthetic raw RI traces selected from the standard set to span its
molecular-weight range. Each panel uses its own signal range and shows
the noise and baseline variation present in the tutorial data.

Notice that:

- Higher MW standards elute earlier (larger molecules excluded from
  pores)
- Lower MW standards elute later (smaller molecules enter pores)
- There’s a spike at injection, and visible noise and drift. This is
  normal for raw data

### Process the standards

Before building a calibration curve, we need to:

1.  Baseline correct each chromatogram
2.  Find the retention time of each peak

The highest single reading depends on the noise. This example takes the
center of the upper half of the peak instead, which averages over many
readings.

``` r

# Correct the baseline of all standards
standards_corrected <- recipe(
  ri_mv + time_min ~ standard_name,
  data = sec_raw_standards
) |>
  update_role(standard_name, new_role = "id") |>
  step_measure_input_long(
    ri_mv,
    location = vars(time_min),
    col_name = "ri"
  ) |>
  step_sec_baseline(measures = "ri") |>
  prep() |>
  bake(new_data = NULL)

# Center of the part of the peak above half its height
peak_center <- function(chrom) {
  top <- chrom$value > max(chrom$value) / 2
  weighted.mean(chrom$location[top], chrom$value[top])
}

peak_data <- standards_corrected |>
  mutate(retention_time = purrr::map_dbl(ri, peak_center)) |>
  select(standard_name, retention_time) |>
  left_join(
    distinct(sec_raw_standards, standard_name, mp, log_mp),
    by = "standard_name"
  ) |>
  arrange(desc(mp))

print(peak_data)
#> # A tibble: 12 × 4
#>    standard_name retention_time     mp log_mp
#>    <chr>                  <dbl>  <dbl>  <dbl>
#>  1 PS-930000               12.3 930000   5.97
#>  2 PS-495000               13.0 495000   5.69
#>  3 PS-270000               13.5 270000   5.43
#>  4 PS-135000               14.2 135000   5.13
#>  5 PS-67500                14.9  67500   4.83
#>  6 PS-33500                15.6  33500   4.53
#>  7 PS-19600                16.1  19600   4.29
#>  8 PS-9680                 16.7   9680   3.99
#>  9 PS-5970                 17.2   5970   3.78
#> 10 PS-2960                 17.9   2960   3.47
#> 11 PS-1270                 18.7   1270   3.10
#> 12 PS-580                  19.5    580   2.76
```

### Build the calibration curve

Now we fit a polynomial relationship between retention time and log(MW):

``` r

# Prepare calibration data in the required format
cal_data <- peak_data |>
  select(standard_name, retention = retention_time, log_mw = log_mp)
ps_cal <- cal_data |> select(retention, log_mw)

# Fit a cubic polynomial for this workflow example
cal_fit <- lm(log_mw ~ poly(retention, 3, raw = TRUE), data = cal_data)

# View fit summary
summary(cal_fit)
#> 
#> Call:
#> lm(formula = log_mw ~ poly(retention, 3, raw = TRUE), data = cal_data)
#> 
#> Residuals:
#>        Min         1Q     Median         3Q        Max 
#> -6.167e-04 -1.171e-04  1.148e-05  1.468e-04  4.889e-04 
#> 
#> Coefficients:
#>                                   Estimate Std. Error t value Pr(>|t|)    
#> (Intercept)                      9.349e+00  4.646e-02 201.248 4.16e-16 ***
#> poly(retention, 3, raw = TRUE)1 -3.172e-02  8.942e-03  -3.547  0.00754 ** 
#> poly(retention, 3, raw = TRUE)2 -2.644e-02  5.677e-04 -46.571 4.99e-11 ***
#> poly(retention, 3, raw = TRUE)3  5.484e-04  1.189e-05  46.125 5.39e-11 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Residual standard error: 0.0003473 on 8 degrees of freedom
#> Multiple R-squared:      1,  Adjusted R-squared:      1 
#> F-statistic: 3.24e+07 on 3 and 8 DF,  p-value: < 2.2e-16

# Calculate R-squared
cat("\nCalibration R² =", round(summary(cal_fit)$r.squared, 5), "\n")
#> 
#> Calibration R² = 1
```

``` r

cal_pred <- cal_data |>
  mutate(
    fitted = predict(cal_fit),
    residual = log_mw - fitted
  )

cal_grid <- tibble(
  retention = seq(
    min(cal_data$retention),
    max(cal_data$retention),
    length.out = 200
  )
)
curve_interval <- predict(
  cal_fit,
  newdata = cal_grid,
  interval = "confidence",
  level = 0.95
)
cal_grid <- bind_cols(cal_grid, as_tibble(curve_interval))

ggplot() +
  geom_ribbon(
    data = cal_grid,
    aes(retention, ymin = lwr, ymax = upr),
    fill = "#A23B72",
    alpha = 0.18
  ) +
  geom_line(
    data = cal_grid,
    aes(retention, fit),
    color = "#A23B72",
    linewidth = 0.8
  ) +
  geom_point(
    data = cal_pred,
    aes(retention, log_mw),
    size = 2.4,
    color = "#2E86AB"
  ) +
  labs(
    x = "Retention time (min)",
    y = expression(log[10](M[p] / Da)),
    title = "Cubic calibration from synthetic standards",
    subtitle = paste("R² =", round(summary(cal_fit)$r.squared, 5))
  ) +
  theme_minimal(base_size = 11)
```

![Scatter chart of twelve synthetic polystyrene standards with a cubic
calibration curve and confidence band. Retention time in minutes is on
the horizontal axis; log10 peak molecular weight in daltons is on the
vertical axis. The curve falls steadily from about 12 to 19.5 minutes
and passes through every
standard.](tutorial-conventional-calibration_files/figure-html/plot-calibration-1.png)

Cubic calibration fitted to the peak retention times of the twelve
synthetic standards. The shaded band is a 95% confidence interval for
the fitted mean curve, not a prediction interval for a future
measurement. It is narrower than the line here.

The fit is almost perfect because the data are synthetic. Real standards
scatter more, since their certified molecular weights and the flow rate
both carry uncertainty. Check that the curve falls over its whole range.
If it turns upward anywhere, one retention time gives the wrong
molecular weight.

### Review calibration fit

Inspect the residuals for structure and compare predicted molecular
weights with the declared `mp` inputs for each standard. R² and RMSE
summarize the fit, but neither has a universal acceptance threshold; set
criteria for the method and its intended use.

``` r

# Calculate % deviation for each standard
cal_pred <- cal_pred |>
  left_join(peak_data |> select(standard_name, mp), by = "standard_name") |>
  mutate(
    predicted_mp = 10^fitted,
    pct_deviation = (predicted_mp - mp) / mp * 100
  )

# Residual plot
p1 <- ggplot(cal_pred, aes(retention, residual)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(size = 3, color = "#2E86AB") +
  geom_segment(aes(xend = retention, yend = 0), alpha = 0.5) +
  labs(
    x = "Retention time (min)",
    y = "Residual in log10(Mp / Da)",
    title = "Calibration residuals"
  ) +
  theme_minimal(base_size = 11)

# Percent deviation bar chart
p2 <- ggplot(cal_pred, aes(reorder(standard_name, mp), pct_deviation)) +
  geom_col(fill = "#2E86AB") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  coord_flip() +
  labs(
    x = "",
    y = "Difference from declared Mp (%)",
    title = "Percent difference by standard"
  ) +
  theme_minimal(base_size = 11)

# Display plots
p1
```

![Residual chart with retention time in minutes on the horizontal axis
and residual in log10 peak molecular weight on the vertical axis. Points
for twelve standards are connected to a zero reference line; their
pattern shows where the cubic fit is above or below each declared
input.](tutorial-conventional-calibration_files/figure-html/validate-calibration-1.png)

Residuals from the cubic fit at the twelve synthetic standards. The
horizontal line marks zero residual.

``` r

p2
```

![Horizontal bar chart of percent difference from the declared peak
molecular-weight input for twelve synthetic standards. Standard names
are listed vertically and deviation is on the horizontal axis. A zero
line marks exact agreement; bars extend to either side according to the
signed
difference.](tutorial-conventional-calibration_files/figure-html/validate-calibration-2.png)

Percent difference between fitted and declared peak molecular-weight
inputs for each synthetic standard. The zero line marks agreement; no
acceptance limits are shown.

``` r

# Calibration quality summary
cat("=== Calibration Quality Summary ===\n\n")
#> === Calibration Quality Summary ===
cat("R-squared:        ", round(summary(cal_fit)$r.squared, 6), "\n")
#> R-squared:         1
cat("Residual Std Err: ", round(summary(cal_fit)$sigma, 4), "log₁₀ MW\n")
#> Residual Std Err:  3e-04 log₁₀ MW
cat("Max |% Deviation|:", round(max(abs(cal_pred$pct_deviation)), 2), "%\n")
#> Max |% Deviation|: 0.14 %
cat("Mean |% Deviation|:", round(mean(abs(cal_pred$pct_deviation)), 2), "%\n")
#> Mean |% Deviation|: 0.05 %
cat("\nCalibration Range:\n")
#> 
#> Calibration Range:
cat("  MW:        ", format(min(peak_data$mp), big.mark = ","), "to",
    format(max(peak_data$mp), big.mark = ","), "Da\n")
#>   MW:         580 to 930,000 Da
cat("  Retention: ", round(min(cal_data$retention), 2), "to",
    round(max(cal_data$retention), 2), "min\n")
#>   Retention:  12.33 to 19.46 min
```

### Save the calibration

Save the fitted calibration object so later recipes can reuse it without
fitting again. This example uses a synthetic PS-50K trace to prepare the
step; `ps_cal` defines the calibration standards.

``` r

data(sec_triple_detect, package = "measure.sec")
calibration_trace <- sec_triple_detect |>
  filter(sample_id == "PS-50K")

calibration_recipe <- recipe(
  ri_signal + elution_time ~ sample_id,
  data = calibration_trace
) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_signal,
    location = vars(elution_time),
    col_name = "ri"
  ) |>
  step_sec_baseline(measures = "ri") |>
  step_sec_conventional_cal(
    measures = "ri",
    standards = ps_cal,
    fit_type = "cubic"
  )

prepped_calibration <- prep(calibration_recipe)
#> Warning: 1288 points (64.4%) are outside calibration range.
#> ℹ Calibration range: 12.33 to 19.46
```

The warning counts baseline readings that lie outside the range of the
standards. It does not affect the calibration.

``` r

# Use a temporary file here; replace it with a managed path in your workflow.
cal_file <- tempfile(fileext = ".rds")
save_sec_calibration(
  prepped_calibration,
  file = cal_file,
  metadata = list(
    date = Sys.Date(),
    column = "<column-id>",
    instrument = "<instrument-id>",
    mobile_phase = "<mobile-phase>",
    flow_rate = "<flow-rate>",
    temperature = "<temperature>"
  )
)
#> ✔ Saved cubic calibration to /tmp/RtmpN0Zjsb/file2d9552a1c3c5.rds
```

> Include the date and method details in the filename or metadata.
> Follow your method criteria to decide when to repeat calibration.

------------------------------------------------------------------------

## Apply the calibration

### Load a saved calibration

``` r

# Load the calibration saved above
cal_saved <- load_sec_calibration(cal_file)
#> ℹ Loaded cubic calibration (R² = 1)

# View the metadata
stopifnot(
  !is.null(cal_saved$user_metadata$date),
  identical(cal_saved$user_metadata$column, "<column-id>")
)
cat("Calibration from:", as.character(cal_saved$user_metadata$date), "\n")
#> Calibration from: 2027-01-01
cat("Column:", cal_saved$user_metadata$column, "\n")
#> Column: <column-id>
cat("Fit type:", cal_saved$fit_type, "\n")
#> Fit type: cubic
```

### Load unknown samples

Each unknown is made from the averages listed beside it. Five samples
have one main population. `Unknown-Bimodal` is a mixture of two.

``` r

data(sec_raw_unknowns)

# View the samples
sec_raw_unknowns |>
  distinct(
    sample_id,
    description,
    true_mw,
    true_mn,
    true_mz,
    true_dispersity
  ) |>
  print()
#> # A tibble: 6 × 6
#>   sample_id       description            true_mw true_mn true_mz true_dispersity
#>   <chr>           <chr>                    <dbl>   <dbl>   <dbl>           <dbl>
#> 1 Unknown-A       Broad distribution PM…   45000   22000   92045            2.05
#> 2 Unknown-B       Medium dispersity PS-…  125000   95000  164474            1.32
#> 3 Unknown-C       Narrow distribution r…   82000   75000   89653            1.09
#> 4 Unknown-Bimodal Bimodal mixture (50K …  140000   78197  213514            1.79
#> 5 Unknown-HMW     Very high MW with agg… 1500000 1200000 2288254            1.25
#> 6 Unknown-LMW     Low MW oligomer region    3500    2800    4375            1.25
```

``` r

sec_raw_unknowns |>
  arrange(sample_id, time_min) |>
  slice(seq(1, n(), by = 10), .by = sample_id) |>
  ggplot(aes(time_min, ri_mv)) +
  geom_line(color = "#2E86AB", linewidth = 0.35) +
  facet_wrap(vars(sample_id), scales = "free_y") +
  labs(
    x = "Elution time (min)",
    y = "RI signal (mV)"
  ) +
  theme_minimal(base_size = 11)
```

![Line chart with six panels, one for each unknown. Elution time from 4
to 22 minutes is on the horizontal axis and raw RI signal in millivolts
on the vertical axis. Each panel shows one peak on a drifting baseline,
except Unknown-Bimodal, which has two overlapping peaks. Unknown-HMW
elutes first, near 11.5 minutes, and Unknown-LMW last, near 18
minutes.](tutorial-conventional-calibration_files/figure-html/plot-unknowns-1.png)

Synthetic raw RI chromatograms of the six unknowns. Each panel has its
own vertical scale.

### Correct a curved baseline

The baseline in these traces drifts along a curve. By default,
[`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md)
draws a straight line from the start of the run to the end, which leaves
part of the drift under the peak. `method = "rf"` follows the curve.

``` r

unknown_a <- sec_raw_unknowns |>
  filter(sample_id == "Unknown-A")

correct_baseline <- function(method) {
  result <- recipe(ri_mv + time_min ~ sample_id, data = unknown_a) |>
    update_role(sample_id, new_role = "id") |>
    step_measure_input_long(
      ri_mv,
      location = vars(time_min),
      col_name = "ri"
    ) |>
    step_sec_baseline(measures = "ri", method = method) |>
    prep() |>
    bake(new_data = NULL)
  tibble(
    method = paste0("method = \"", method, "\""),
    time_min = result$ri[[1]]$location,
    ri_mv = result$ri[[1]]$value
  )
}

bind_rows(correct_baseline("linear"), correct_baseline("rf")) |>
  slice(seq(1, n(), by = 10), .by = method) |>
  ggplot(aes(time_min, ri_mv)) +
  geom_hline(yintercept = 0, color = "gray50") +
  geom_line(color = "#2E86AB", linewidth = 0.35) +
  facet_wrap(vars(method), ncol = 1) +
  coord_cartesian(ylim = c(-5, 15)) +
  labs(
    x = "Elution time (min)",
    y = "Baseline-corrected RI signal (mV)"
  ) +
  theme_minimal(base_size = 11)
```

![Two-panel line chart of the baseline-corrected RI signal of Unknown-A
against elution time, with the vertical axis cut off at 15 millivolts.
In the upper panel, method linear, the signal before and after the peak
curves away from zero. In the lower panel, method rf, it stays at zero
on both sides of the
peak.](tutorial-conventional-calibration_files/figure-html/curved-baseline-1.png)

Unknown-A after two baseline corrections, zoomed in on the baseline. The
straight line between the ends of the run leaves several millivolts of
drift on both sides of the peak. The robust local fit does not.

A few millivolts matter. Mn gives extra weight to signal at low
molecular weight, and Mw and Mz to signal at high molecular weight, so a
small error far from the peak can change them a lot.

### Analyze the unknown samples

One recipe handles all six samples.
[`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md)
finds each peak and limits the averages to it.

``` r

rec_unknowns <- recipe(ri_mv + time_min ~ sample_id, data = sec_raw_unknowns) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    ri_mv,
    location = vars(time_min),
    col_name = "ri"
  ) |>
  step_sec_baseline(measures = "ri", method = "rf") |>
  step_sec_integration_window(measures = "ri") |>
  step_sec_conventional_cal(measures = "ri", calibration = cal_saved) |>
  step_sec_mw_averages(measures = "ri")

results <- prep(rec_unknowns) |> bake(new_data = NULL)
#> ℹ Using pre-loaded cubic calibration (R² = 1)

results |>
  select(sample_id, mw_mn, mw_mw, mw_mz, mw_dispersity)
#> # A tibble: 6 × 5
#>   sample_id          mw_mn    mw_mw    mw_mz mw_dispersity
#>   <chr>              <dbl>    <dbl>    <dbl>         <dbl>
#> 1 Unknown-A         22313.   44335.   83850.          1.99
#> 2 Unknown-B         94508.  125846.  167824.          1.33
#> 3 Unknown-C         74501.   82725.   92082.          1.11
#> 4 Unknown-Bimodal   77622.  140973.  218321.          1.82
#> 5 Unknown-HMW     1194522. 1565952. 2781619.          1.31
#> 6 Unknown-LMW        2792.    3519.    4439.          1.26
```

The chunk hides two warnings. One says that noise readings just below
zero were set to zero. The other says that some samples elute outside
the calibrated range, which matters for the comparison below.

### Compare with the assigned values

``` r

# Share of each peak between the first and last standard
calibrated_share <- function(chrom, window) {
  in_peak <- chrom$location >= window$start & chrom$location <= window$end
  in_range <- chrom$location >= min(ps_cal$retention) &
    chrom$location <= max(ps_cal$retention)
  sum(chrom$value[in_peak & in_range]) / sum(chrom$value[in_peak])
}
```

``` r

validation <- results |>
  mutate(calibrated = purrr::map2_dbl(ri, .integration_window, calibrated_share)) |>
  select(sample_id, mw_mn, mw_mw, mw_mz, calibrated) |>
  left_join(
    distinct(sec_raw_unknowns, sample_id, true_mn, true_mw, true_mz),
    by = "sample_id"
  )

validation |>
  transmute(
    sample_id,
    `Assigned Mw` = true_mw,
    `Calc Mw` = round(mw_mw),
    `Mn difference %` = round((mw_mn / true_mn - 1) * 100, 1),
    `Mw difference %` = round((mw_mw / true_mw - 1) * 100, 1),
    `Mz difference %` = round((mw_mz / true_mz - 1) * 100, 1),
    `In calibrated range %` = round(calibrated * 100)
  ) |>
  knitr::kable()
```

| sample_id | Assigned Mw | Calc Mw | Mn difference % | Mw difference % | Mz difference % | In calibrated range % |
|:---|---:|---:|---:|---:|---:|---:|
| Unknown-A | 45000 | 44335 | 1.4 | -1.5 | -8.9 | 100 |
| Unknown-B | 125000 | 125846 | -0.5 | 0.7 | 2.0 | 100 |
| Unknown-C | 82000 | 82725 | -0.7 | 0.9 | 2.7 | 100 |
| Unknown-Bimodal | 140000 | 140973 | -0.7 | 0.7 | 2.3 | 100 |
| Unknown-HMW | 1500000 | 1565952 | -0.5 | 4.4 | 21.6 | 21 |
| Unknown-LMW | 3500 | 3519 | -0.3 | 0.5 | 1.5 | 100 |

For the five samples inside the calibrated range, Mn and Mw agree with
the assigned values within 2%. Mz depends on the far edge of the peak,
where signal and noise are hard to tell apart, so it agrees less well
for the broad `Unknown-A`.

About four fifths of `Unknown-HMW` elutes before the first standard. Its
molecular weights come from the fitted curve continued past 930,000 Da,
where no standard supports it. Use larger standards for such a sample.
If the calibration is fitted with `extrapolation = "none"`,
[`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
stops with an error instead.

``` r

# Parity plot: calculated vs assigned values
parity_limits <- range(c(validation$true_mw, validation$mw_mw), finite = TRUE)

ggplot(validation, aes(true_mw, mw_mw)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
  geom_point(
    aes(shape = calibrated > 0.99),
    size = 4,
    color = "#2E86AB",
    show.legend = FALSE
  ) +
  scale_shape_manual(values = c("TRUE" = 19, "FALSE" = 1)) +
  scale_x_log10(limits = parity_limits, labels = scales::label_comma()) +
  scale_y_log10(limits = parity_limits, labels = scales::label_comma()) +
  labs(
    x = "Assigned Mw (Da)",
    y = "Calculated Mw (Da)",
    title = "Calculated and assigned Mw"
  ) +
  coord_equal(xlim = parity_limits, ylim = parity_limits) +
  theme_minimal(base_size = 11)
```

![Log-scale chart comparing assigned Mw on the horizontal axis with
calculated Mw on the vertical axis, both in daltons, from 3,500 to 1.5
million. All six points lie on or very close to the dashed identity
line. The point with the highest molecular weight is drawn as an open
circle.](tutorial-conventional-calibration_files/figure-html/validation-plot-1.png)

Calculated and assigned weight-average molecular weights of the six
synthetic unknowns. The dashed line marks agreement. The open point is
Unknown-HMW, which elutes mostly outside the calibrated range.

## Special case: bimodal signal

`Unknown-Bimodal` is a mixture of 40% by mass with an Mw of 50,000 Da
and 60% with an Mw of 200,000 Da. Its averages describe the mixture and
neither component, so look at the distribution too.

``` r

result_bimodal <- results |>
  filter(sample_id == "Unknown-Bimodal")
window_bimodal <- result_bimodal$.integration_window[[1]]

cat("  Mn =", round(result_bimodal$mw_mn), "Da\n")
#>   Mn = 77622 Da
cat("  Mw =", round(result_bimodal$mw_mw), "Da\n")
#>   Mw = 140973 Da
cat("  Dispersity =", round(result_bimodal$mw_dispersity, 2), "\n")
#>   Dispersity = 1.82

# Pair the RI response with the calibrated MW at each time
ri_curve <- as.data.frame(result_bimodal$ri[[1]]) |>
  rename(ri_response = value)

mw_curve <- as.data.frame(result_bimodal$mw[[1]]) |>
  transmute(location, molecular_weight = 10^value)

bimodal_chrom <- ri_curve |>
  left_join(mw_curve, by = "location") |>
  filter(location >= window_bimodal$start, location <= window_bimodal$end)

ggplot(bimodal_chrom, aes(molecular_weight, ri_response)) +
  geom_line(color = "#2E86AB", linewidth = 0.4) +
  geom_vline(
    xintercept = c(50000, 200000),
    linetype = "dashed",
    color = "#A23B72"
  ) +
  scale_x_log10(labels = scales::label_comma()) +
  labs(
    x = "Calibrated molecular weight (Da)",
    y = "Baseline-corrected RI signal (mV)",
    title = "Synthetic bimodal sample",
    subtitle = "Dashed lines mark the Mw of the two components"
  ) +
  theme_minimal(base_size = 11)
```

![Line chart of baseline-corrected RI response against calibrated
molecular weight in daltons on a logarithmic horizontal axis. The trace
has two overlapping maxima, a smaller one near 47,000 Da and a larger
one near 180,000 Da. Dashed vertical lines mark 50,000 and 200,000
Da.](tutorial-conventional-calibration_files/figure-html/bimodal-1.png)

RI response of the bimodal sample against calibrated molecular weight.
Dashed lines mark the Mw of the two components. Each maximum lies
slightly below its line, because the most abundant molecular weight of a
distribution is lower than its Mw.

## Troubleshooting

| Problem | Possible Cause | Solution |
|----|----|----|
| MW values all NA | Retention times outside calibration range | Check supported locations; use standards that bracket the sample range |
| Very high error for HMW samples | Extrapolation beyond highest standard | Use higher MW standards or additional standards or a method validated for that range |
| Dispersity \> 3 | Broad or multiple populations, integration, or baseline effects | Inspect the trace and method support before interpreting |
| Negative detector response | Low signal or baseline correction | Inspect raw and corrected signals; do not interpret a negative response as molecular weight |
| Inconsistent results day-to-day | Calibration drift | Rebuild calibration; check column condition |

## Summary

You processed twelve raw standards, saved a calibration, applied it to
six unknowns and compared the results with the values they were made
from.

### Key points

- **Choose standards**: Use suitable standards that bracket the
  molecular-weight range of interest
- **Review calibration fit**: Inspect residuals and compare deviations
  with method-specific criteria
- **Look at the baseline**: A straight line between the ends of a run
  does not correct a curved drift
- **Watch for extrapolation**: MW values outside your calibration range
  are unreliable
- **Save calibrations with metadata**: Include date, column, conditions
  for traceability
- **Set a recalibration schedule**: Follow your method and lab criteria;
  recheck calibration when the column, mobile phase, or system
  suitability changes

## Next steps

| Task | Resource |
|----|----|
| Multi-detector analysis | [Triple Detection Tutorial](https://jameshwade.github.io/measure.sec/articles/triple-detection.md) |
| Single-angle scattering estimates | [MALS Detection Guide](https://jameshwade.github.io/measure.sec/articles/mals-detection.md) |
| Save/load calibrations | [Calibration Management](https://jameshwade.github.io/measure.sec/articles/calibration-management.md) |
| Set up QC checks | [System Suitability](https://jameshwade.github.io/measure.sec/articles/system-suitability.md) |

## Session information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] ggplot2_4.0.5          tidyr_1.3.2            measure.sec_0.0.0.9000
#> [4] measure_0.0.1.9005     recipes_1.4.0          dplyr_1.2.1           
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.6        xfun_0.64           bslib_0.12.0       
#>  [4] lattice_0.23-1      vctrs_0.7.4         tools_4.6.2        
#>  [7] generics_0.1.4      parallel_4.6.2      tibble_3.3.1       
#> [10] pkgconfig_2.0.3     Matrix_1.7-6        data.table_1.18.6.1
#> [13] RColorBrewer_1.1-3  S7_1.0.1            desc_1.4.3         
#> [16] lifecycle_1.0.5     compiler_4.6.2      farver_2.1.2       
#> [19] textshaping_1.1.0   codetools_0.2-20    htmltools_0.5.9    
#> [22] class_7.3-24        sass_0.5.0          yaml_2.3.12        
#> [25] prodlim_2026.03.11  pillar_1.11.1       pkgdown_2.2.1      
#> [28] jquerylib_0.1.4     MASS_7.3-66         cachem_1.1.0       
#> [31] gower_1.0.2         rpart_4.1.27        parallelly_1.50.0  
#> [34] lava_1.12           tidyselect_1.2.1    digest_0.6.39      
#> [37] future_1.83.0       purrr_1.3.0         listenv_1.2.0      
#> [40] labeling_0.4.3      splines_4.6.2       fastmap_1.2.0      
#> [43] grid_4.6.2          cli_3.6.6           magrittr_2.0.5     
#> [46] utf8_1.2.6          survival_3.8-12     future.apply_1.21.0
#> [49] withr_3.0.3         scales_1.4.0        lubridate_1.9.5    
#> [52] timechange_0.4.0    rmarkdown_2.33      globals_0.21.0     
#> [55] otel_0.3.0          nnet_7.3-21         timeDate_4052.112  
#> [58] ragg_1.6.0          evaluate_1.0.5      knitr_1.53         
#> [61] hardhat_1.4.4       rlang_1.3.0         Rcpp_1.1.2         
#> [64] glue_1.8.1          ipred_0.9-16        jsonlite_2.1.0     
#> [67] R6_2.6.1            IDPmisc_1.1.21      systemfonts_1.3.6  
#> [70] fs_2.1.0
```
