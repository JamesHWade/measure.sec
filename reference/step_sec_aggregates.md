# Quantify Protein Aggregates and Fragments in SEC

`step_sec_aggregates()` creates a *specification* of a recipe step that
quantifies high molecular weight species (HMWS/aggregates), monomers,
and low molecular weight species (LMWS/fragments) from protein SEC
chromatograms.

## Usage

``` r
step_sec_aggregates(
  recipe,
  measures = NULL,
  monomer_start = NULL,
  monomer_end = NULL,
  method = c("tallest", "manual"),
  hmws_threshold = 0.001,
  include_main_peak = TRUE,
  output_prefix = "purity_",
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_aggregates")
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of measure columns to analyze. If `NULL`, analyzes
  all measure columns.

- monomer_start:

  Start of the monomer peak region (in location units, typically
  minutes). If `NULL`, automatically determined.

- monomer_end:

  End of the monomer peak region. If `NULL`, automatically determined.

- method:

  Method for peak boundary detection when `monomer_start` or
  `monomer_end` is `NULL`:

  - `"tallest"` (default): Uses the tallest peak as monomer. See Details
    for where it puts the limits

  - `"manual"`: Requires explicit boundaries

- hmws_threshold:

  Minimum fraction of monomer height to consider as HMWS signal. Default
  is 0.001 (0.1%). Signal before the monomer region that is lower than
  this, or that cannot be told from noise, is treated as baseline and
  adds no area.

- include_main_peak:

  Logical. Include the main peak boundaries in output? Default is TRUE.

- output_prefix:

  Prefix for output columns. Default is `"purity_"`. Creates columns:
  `{prefix}hmws`, `{prefix}monomer`, `{prefix}lmws`.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

## Value

An updated recipe with new columns containing aggregate percentages:

- purity_hmws:

  Percent high molecular weight species (aggregates)

- purity_monomer:

  Percent monomer (main peak)

- purity_lmws:

  Percent low molecular weight species (fragments)

- purity_main_start:

  Start of main peak region (if include_main_peak)

- purity_main_end:

  End of main peak region (if include_main_peak)

## Details

Aggregate analysis is critical for biopharmaceutical characterization:

- HMWS (High Molecular Weight Species): Elute before the monomer peak.
  Includes dimers, trimers, and higher-order aggregates.

- Monomer: The main therapeutic protein peak.

- LMWS (Low Molecular Weight Species): Elute after the monomer peak.
  Includes fragments, clips, and degradation products.

**Calculation Method:** \$\$\\ HMWS = \frac{A\_{HMWS}}{A\_{total}}
\times 100\$\$ \$\$\\ Monomer = \frac{A\_{monomer}}{A\_{total}} \times
100\$\$ \$\$\\ LMWS = \frac{A\_{LMWS}}{A\_{total}} \times 100\$\$

where A represents integrated peak areas. Baseline noise keeps its sign,
so it cancels instead of adding area. Dips that stand out from the noise
count as zero. A chromatogram without any area gives `NA` with a
warning.

**Automatic monomer limits:** Going out from the top of the tallest
peak, each limit is where the signal reaches the baseline, or the valley
before the signal rises again. The baseline is 0.1% of the peak height,
or the noise if that is higher.

A species that only shows as a shoulder has no valley, so it counts as
monomer. The step warns when the base of the peak is wider than one peak
would be, which a shoulder or a slow tail can cause. It gives no warning
when two species are so close that they look like one wide peak. A small
species that touches the main peak can also count as monomer without a
warning when it is close to the noise. Set `monomer_start` and
`monomer_end` if you know where to divide them.

**Regulatory Importance:**

- ICH Q6B requires aggregate content specification

- USP \<129\> provides guidance on aggregate testing

- Typical acceptance: HMWS \< 5%, Monomer \> 95%

## Note

For accurate results:

- Baseline correct the chromatogram first

- Ensure proper column resolution (especially for dimer separation)

- Use UV detection at 280 nm (or 214 nm for higher sensitivity)

## See also

Other sec-protein:
[`step_sec_oligomer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_oligomer.md),
[`step_sec_protein()`](https://jameshwade.github.io/measure.sec/reference/step_sec_protein.md)

## Examples

``` r
library(recipes)
library(measure)

# An antibody after heat stress: 94% monomer, 5% larger and 1% smaller species
run <- subset(sec_protein, sample_id == "mAb-Stressed-1")

rec <- recipe(uv_280_signal + elution_time ~ sample_id, data = run) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    uv_280_signal,
    location = vars(elution_time),
    col_name = "uv"
  ) |>
  step_sec_baseline()

# Known limits of the monomer peak
rec |>
  step_sec_aggregates(monomer_start = 15.1, monomer_end = 17.4) |>
  prep() |>
  bake(new_data = NULL) |>
  dplyr::select(dplyr::starts_with("purity_"))
#> # A tibble: 1 × 5
#>   purity_hmws purity_monomer purity_lmws purity_main_start purity_main_end
#>         <dbl>          <dbl>       <dbl>             <dbl>           <dbl>
#> 1        4.99           94.1       0.958              15.1            17.4

# Automatic peak detection
rec |>
  step_sec_aggregates(method = "tallest") |>
  prep() |>
  bake(new_data = NULL) |>
  dplyr::select(dplyr::starts_with("purity_"))
#> # A tibble: 1 × 5
#>   purity_hmws purity_monomer purity_lmws purity_main_start purity_main_end
#>         <dbl>          <dbl>       <dbl>             <dbl>           <dbl>
#> 1        4.99           94.0       0.962              15.2            16.8
```
