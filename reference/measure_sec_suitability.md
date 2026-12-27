# System Suitability Test for SEC

Performs comprehensive system suitability testing for SEC analysis,
evaluating resolution, plate count, asymmetry, and other quality
metrics.

## Usage

``` r
measure_sec_suitability(
  data = NULL,
  peaks,
  reference_peaks = NULL,
  injected_mass = NULL,
  criteria = NULL,
  column_length = NULL,
  detected_mass = NULL
)
```

## Arguments

- data:

  A data frame or tibble containing chromatogram data with at minimum
  retention times and peak parameters.

- peaks:

  A data frame with peak information. Must contain columns:

  - `retention`: Peak retention time

  - `width`: Peak width at half height

  - `area`: Peak area, required for replicate area precision

  - `name`: Peak identity for resolution and replicate checks

  - `replicate`: Injection ID. Supplying this column requests retention
    and area RSD for every peak across all injections.

- reference_peaks:

  Two distinct peak names. Reports the lowest resolution across
  injections. Each peak must occur exactly once in each injection.

- injected_mass, detected_mass:

  Injected and independently measured recovered mass in the same units
  (for example, mg). Supplying either requests recovery. Normalized peak
  areas cannot replace measured mass.

- criteria:

  Named numeric limits overriding the defaults. Omitted limits keep
  their default values.

- column_length:

  Column length in cm (for plates per meter calculation).

## Value

A list of class `sec_suitability` containing:

- results:

  Metrics with limits and decisions. Missing evidence gives an
  incomplete result and prevents an overall pass.

- status:

  PASSED, FAILED or INCOMPLETE. A known failure takes precedence.

- passed:

  Logical indicating if all criteria passed

- summary:

  Character summary of results

- criteria:

  Criteria used for evaluation

## Details

System suitability testing (SST) verifies that the chromatographic
system is performing adequately before, during, and after sample
analysis.

**Standard SEC SST Parameters:**

- Resolution: Rs \>= 1.5 between critical pair

- Plate count: N \>= specified minimum

- Tailing factor: 0.8 \<= Tf \<= 1.5

- Mass recovery: 95-105%

- Retention time RSD: \<= 1.0%

- Peak area RSD: \<= 2.0%

**Regulatory References:**

- USP \<621\> Chromatography

- ICH Q2(R1) Validation

- EP 2.2.46 Chromatographic Separation Techniques

## See also

Other sec-qc:
[`measure_sec_asymmetry()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_asymmetry.md),
[`measure_sec_column_performance()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_column_performance.md),
[`measure_sec_plate_count()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_plate_count.md),
[`measure_sec_recovery()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_recovery.md),
[`measure_sec_resolution()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_resolution.md),
[`measure_sec_uncertainty_budget()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_uncertainty_budget.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Define peaks from integration results
peaks <- data.frame(
  name = c("aggregate", "dimer", "monomer", "fragment"),
  retention = c(7.2, 8.5, 9.8, 11.5),
  width = c(0.3, 0.25, 0.28, 0.35),
  area = c(2.1, 5.3, 89.2, 3.4)
)

# Run system suitability
sst <- measure_sec_suitability(
  peaks = peaks,
  reference_peaks = c("dimer", "monomer"),
  injected_mass = 0.200, # mg
  detected_mass = 0.195, # mg from an independent calibration
  column_length = 30
)

print(sst)
} # }
```
