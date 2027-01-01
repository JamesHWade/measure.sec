# Multi-Detector SEC Data

A synthetic dataset containing multi-detector Size Exclusion
Chromatography (SEC) responses for 12 example polymer samples.

## Usage

``` r
sec_triple_detect
```

## Format

A tibble with 24,012 rows and 11 columns:

- sample_id:

  Character. Unique sample identifier (e.g., "PS-10K", "PMMA-Low")

- sample_type:

  Character. Either "standard" (narrow dispersity calibrants) or
  "sample"

- polymer_type:

  Character. Polymer type: "polystyrene", "pmma", "peg", or "copolymer"

- elution_time:

  Numeric. Elution time in minutes (5-25 min range)

- ri_signal:

  Numeric. Refractive index detector signal (reference detector)

- uv_signal:

  Numeric. UV detector signal at 280 nm

- mals_signal:

  Numeric. Multi-angle light scattering detector signal

- known_mw:

  Numeric. True weight-average molecular weight (Mw) in g/mol

- known_dispersity:

  Numeric. True dispersity (Mw/Mn)

- dn_dc:

  Numeric. Refractive index increment in mL/g

- extinction_coef:

  Numeric. UV extinction coefficient in mL/(mg\*cm)

## Source

Synthetic data generated for package testing and examples.

## Details

Each trace is made from the sample's `known_mw` and `known_dispersity`.
After a baseline correction and a cubic calibration on
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md),
the averages over the peak are within 1\\ those values. Use
[`step_sec_integration_window`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md)
to find the peak.

**Simulation:**

- The mass distribution is log-normal in molecular weight

- Every polymer elutes along the cubic calibration of
  [`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md)

- Gaussian broadening with a standard deviation of 0.1 min. Without
  correction it raises Mw and lowers Mn by about 0.5\\

- The flow rate is 1 mL/min

**Sample Composition:**

- 5 polystyrene standards (1K to 500K MW, narrow dispersity ~1.01-1.05)

- 3 PMMA samples (25K to 200K MW, broader dispersity 1.8-2.2)

- 2 PEG samples (5K and 20K MW, low dispersity ~1.1-1.15)

- 2 copolymer samples (40K and 80K MW, intermediate dispersity 1.5-1.7)

**Multi-Detector Features:**

- UV sees the sample 0.05 mL before RI and MALS 0.15 mL after RI.
  Correct this with
  [`step_sec_detector_delay`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md)
  and `delay_volumes = c(uv = -0.05, mals = 0.15)`

- Different detector responses based on polymer chemistry

- PEG has no UV response (extinction_coef = 0)

- Scattering is proportional to concentration times molecular weight in
  each slice, with no angular dependence

**Signal Characteristics:**

- Gaussian noise of 0.2\\ height, so the baseline has readings below
  zero

- Slight baseline drift

**Typical SEC Workflow:**

1.  Convert to measure format with
    [`step_measure_input_long`](https://jameshwade.github.io/measure/reference/step_measure_input_long.html)

2.  Correct inter-detector delays with
    [`step_sec_detector_delay`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md)

3.  Apply baseline correction with
    [`step_sec_baseline`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md)

4.  Process detectors with
    [`step_sec_ri`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md)
    or
    [`step_sec_uv`](https://jameshwade.github.io/measure.sec/reference/step_sec_uv.md)

5.  Convert to concentration with
    [`step_sec_concentration`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md)

6.  Apply a calibration with
    [`step_sec_conventional_cal`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)

7.  Calculate MW averages with
    [`step_sec_mw_averages`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)

## See also

Other sec-data:
[`sec_branched`](https://jameshwade.github.io/measure.sec/reference/sec_branched.md),
[`sec_calibration_standards`](https://jameshwade.github.io/measure.sec/reference/sec_calibration_standards.md),
[`sec_copolymer`](https://jameshwade.github.io/measure.sec/reference/sec_copolymer.md),
[`sec_pmma_standards`](https://jameshwade.github.io/measure.sec/reference/sec_pmma_standards.md),
[`sec_protein`](https://jameshwade.github.io/measure.sec/reference/sec_protein.md),
[`sec_ps_standards`](https://jameshwade.github.io/measure.sec/reference/sec_ps_standards.md),
[`sec_raw_multidetector`](https://jameshwade.github.io/measure.sec/reference/sec_raw_multidetector.md),
[`sec_raw_standards`](https://jameshwade.github.io/measure.sec/reference/sec_raw_standards.md),
[`sec_raw_unknowns`](https://jameshwade.github.io/measure.sec/reference/sec_raw_unknowns.md),
[`sec_system_suitability`](https://jameshwade.github.io/measure.sec/reference/sec_system_suitability.md)

## Examples

``` r
if (FALSE) { # \dontrun{
library(recipes)
library(measure)
library(measure.sec)

# Load the dataset
data(sec_triple_detect)

# View sample distribution
table(sec_triple_detect$polymer_type)

# Plot RI chromatograms for polystyrene standards
library(ggplot2)
sec_triple_detect |>
  dplyr::filter(polymer_type == "polystyrene") |>
  ggplot(aes(elution_time, ri_signal, color = sample_id)) +
  geom_line() +
  labs(x = "Elution Time (min)", y = "RI Signal", color = "Sample")

# Process with SEC recipe
rec <- recipe(~ ., data = sec_triple_detect) |>
  step_measure_input_long(ri_signal, location = vars(elution_time), col_name = "ri") |>
  step_sec_baseline(measures = "ri") |>
  step_sec_ri(dn_dc_column = "dn_dc") |>
  prep()
} # }
```
