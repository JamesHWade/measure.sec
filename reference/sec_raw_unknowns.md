# Raw SEC Unknown Samples with Assigned Molecular Weights

Synthetic SEC chromatograms with assigned molecular weights, including
bimodal distributions and high molecular weight shoulders.

## Usage

``` r
sec_raw_unknowns
```

## Format

A tibble with approximately 65,000 rows and 8 columns:

- sample_id:

  Character. Sample identifier

- description:

  Character. Sample description and type

- true_mw:

  Numeric. Assigned weight-average MW in Da

- true_mn:

  Numeric. Assigned number-average MW in Da

- true_mz:

  Numeric. Assigned z-average MW in Da

- true_dispersity:

  Numeric. Assigned dispersity

- time_min:

  Numeric. Elution time in minutes

- ri_mv:

  Numeric. RI detector signal in millivolts (raw)

## Source

Synthetic data generated for package tutorials.

## Details

Each trace is made from the averages listed beside it, along the same
calibration and with the same broadening as
[`sec_raw_standards`](https://jameshwade.github.io/measure.sec/reference/sec_raw_standards.md).
The baseline drifts by 1 to 3 mV along a curve. Use
[`step_sec_baseline`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md)
with `method = "rf"` to follow it. Mn and Mw then agree with the
assigned values within 2\\ between the standards.

**Sample Types:**

- **Unknown-A**: Broad distribution (dispersity ~2.0)

- **Unknown-B**: Medium dispersity (~1.3)

- **Unknown-C**: Narrow distribution (~1.1)

- **Unknown-Bimodal**: Mixture of 40\\ with Mw 200K

- **Unknown-HMW**: Very high MW (1.5M) with 5\\ elutes mostly before the
  largest standard in
  [`sec_raw_standards`](https://jameshwade.github.io/measure.sec/reference/sec_raw_standards.md)

- **Unknown-LMW**: Low MW oligomers (~3.5K)

**Educational Value:** Compare calculated MW values with the simulation
inputs and investigate differences from calibration, integration and
signal processing.

## See also

[`sec_raw_standards`](https://jameshwade.github.io/measure.sec/reference/sec_raw_standards.md)
for calibration standards
[`step_sec_mw_averages`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
for MW calculation

Other sec-data:
[`sec_branched`](https://jameshwade.github.io/measure.sec/reference/sec_branched.md),
[`sec_calibration_standards`](https://jameshwade.github.io/measure.sec/reference/sec_calibration_standards.md),
[`sec_copolymer`](https://jameshwade.github.io/measure.sec/reference/sec_copolymer.md),
[`sec_pmma_standards`](https://jameshwade.github.io/measure.sec/reference/sec_pmma_standards.md),
[`sec_protein`](https://jameshwade.github.io/measure.sec/reference/sec_protein.md),
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md),
[`sec_raw_multidetector`](https://jameshwade.github.io/measure.sec/reference/sec_raw_multidetector.md),
[`sec_raw_standards`](https://jameshwade.github.io/measure.sec/reference/sec_raw_standards.md),
[`sec_system_suitability`](https://jameshwade.github.io/measure.sec/reference/sec_system_suitability.md),
[`sec_triple_detect`](https://jameshwade.github.io/measure.sec/reference/sec_triple_detect.md)

Other sec-raw:
[`sec_raw_multidetector`](https://jameshwade.github.io/measure.sec/reference/sec_raw_multidetector.md),
[`sec_raw_standards`](https://jameshwade.github.io/measure.sec/reference/sec_raw_standards.md)

## Examples

``` r
data(sec_raw_unknowns)

# View sample information
unique(sec_raw_unknowns[,
  c("sample_id", "description", "true_mw", "true_dispersity")])
#> # A tibble: 6 × 4
#>   sample_id       description                   true_mw true_dispersity
#>   <chr>           <chr>                           <dbl>           <dbl>
#> 1 Unknown-A       Broad distribution PMMA-like    45000            2.05
#> 2 Unknown-B       Medium dispersity PS-like      125000            1.32
#> 3 Unknown-C       Narrow distribution reference   82000            1.09
#> 4 Unknown-Bimodal Bimodal mixture (50K + 200K)   140000            1.79
#> 5 Unknown-HMW     Very high MW with aggregates  1500000            1.25
#> 6 Unknown-LMW     Low MW oligomer region           3500            1.25

# Plot the bimodal sample
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  library(dplyr)

  sec_raw_unknowns |>
    filter(sample_id == "Unknown-Bimodal") |>
    ggplot(aes(time_min, ri_mv)) +
    geom_line() +
    labs(
      x = "Time (min)",
      y = "RI Signal (mV)",
      title = "Bimodal Distribution",
      subtitle = "Mixture of 50K and 200K components"
    ) +
    theme_minimal()
}

```
