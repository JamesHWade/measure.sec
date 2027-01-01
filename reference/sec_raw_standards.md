# Raw SEC Calibration Standards

Synthetic SEC chromatograms of polystyrene narrow standards with noise,
baseline drift and injection artifacts for tutorial examples.

## Usage

``` r
sec_raw_standards
```

## Format

A tibble with approximately 130,000 rows and 6 columns:

- standard_name:

  Character. Standard identifier (e.g., "PS-67500")

- mp:

  Numeric. Assigned peak molecular weight in Da

- log_mp:

  Numeric. log10(Mp) for calibration curve fitting

- dispersity:

  Numeric. Assigned dispersity for the simulation

- time_min:

  Numeric. Elution time in minutes

- ri_mv:

  Numeric. RI detector signal in millivolts (raw, unprocessed)

## Source

Synthetic data generated for package tutorials.

## Details

Each trace is made from the `mp` and `dispersity` listed beside it. The
mass distribution is log-normal in molecular weight, with its maximum at
`mp`, and elutes along the cubic calibration of
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md).
Gaussian broadening has a standard deviation of 0.1 min. The flow rate
is 1 mL/min.

The simulated signals have not been processed. They include:

**Simulated Signal Features:**

- Gaussian noise of 0.8 mV plus 2\\

- Baseline drift of 1 to 2 mV along a curve, from temperature
  fluctuations

- Injection artifacts at start of run

**Standards Included:** 12 polystyrene narrow standards spanning 580 Da
to 930,000 Da, covering the typical analytical SEC range. Standards are
based on commercial kit values.

**Typical Tutorial Workflow:**

1.  Load raw data and inspect for quality

2.  Apply baseline correction with
    [`step_sec_baseline`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md)

3.  Identify peak retention times

4.  Build calibration curve with
    [`step_sec_conventional_cal`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)

## See also

[`sec_raw_unknowns`](https://jameshwade.github.io/measure.sec/reference/sec_raw_unknowns.md)
for unknown samples to analyze
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md)
for pre-processed calibration data
[`step_sec_conventional_cal`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
for calibration step

Other sec-data:
[`sec_branched`](https://jameshwade.github.io/measure.sec/reference/sec_branched.md),
[`sec_calibration_standards`](https://jameshwade.github.io/measure.sec/reference/sec_calibration_standards.md),
[`sec_copolymer`](https://jameshwade.github.io/measure.sec/reference/sec_copolymer.md),
[`sec_pmma_standards`](https://jameshwade.github.io/measure.sec/reference/sec_pmma_standards.md),
[`sec_protein`](https://jameshwade.github.io/measure.sec/reference/sec_protein.md),
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md),
[`sec_raw_multidetector`](https://jameshwade.github.io/measure.sec/reference/sec_raw_multidetector.md),
[`sec_raw_unknowns`](https://jameshwade.github.io/measure.sec/reference/sec_raw_unknowns.md),
[`sec_system_suitability`](https://jameshwade.github.io/measure.sec/reference/sec_system_suitability.md),
[`sec_triple_detect`](https://jameshwade.github.io/measure.sec/reference/sec_triple_detect.md)

Other sec-raw:
[`sec_raw_multidetector`](https://jameshwade.github.io/measure.sec/reference/sec_raw_multidetector.md),
[`sec_raw_unknowns`](https://jameshwade.github.io/measure.sec/reference/sec_raw_unknowns.md)

## Examples

``` r
data(sec_raw_standards)

# View available standards
unique(sec_raw_standards[, c("standard_name", "mp", "dispersity")])
#> # A tibble: 12 × 3
#>    standard_name     mp dispersity
#>    <chr>          <dbl>      <dbl>
#>  1 PS-580           580       1.06
#>  2 PS-1270         1270       1.04
#>  3 PS-2960         2960       1.03
#>  4 PS-5970         5970       1.02
#>  5 PS-9680         9680       1.02
#>  6 PS-19600       19600       1.02
#>  7 PS-33500       33500       1.02
#>  8 PS-67500       67500       1.02
#>  9 PS-135000     135000       1.01
#> 10 PS-270000     270000       1.01
#> 11 PS-495000     495000       1.02
#> 12 PS-930000     930000       1.02

# Plot a single standard (shows noise and baseline)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  library(dplyr)

  sec_raw_standards |>
    filter(standard_name == "PS-67500") |>
    ggplot(aes(time_min, ri_mv)) +
    geom_line() +
    labs(
      x = "Time (min)",
      y = "RI Signal (mV)",
      title = "Raw PS-67500 Standard",
      subtitle = "Note baseline drift and noise"
    ) +
    theme_minimal()
}

```
