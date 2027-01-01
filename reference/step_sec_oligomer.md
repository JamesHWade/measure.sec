# Oligomeric Species Analysis for Protein SEC

`step_sec_oligomer()` creates a *specification* of a recipe step that
identifies and quantifies individual oligomeric species (monomer, dimer,
trimer, etc.) in protein SEC chromatograms.

## Usage

``` r
step_sec_oligomer(
  recipe,
  measures = NULL,
  monomer_mw = NULL,
  peak_detection = c("auto", "manual"),
  peaks = NULL,
  species = c("monomer", "dimer", "trimer", "hmw", "lmw"),
  mw_tolerance = 0.15,
  mw_column = NULL,
  min_area_pct = 0.1,
  output_prefix = "oligo_",
  role = NA,
  trained = FALSE,
  skip = FALSE,
  id = recipes::rand_id("sec_oligomer"),
  mw_scale = NULL
)
```

## Arguments

- recipe:

  A recipe object.

- measures:

  Character vector of measure columns to analyze. If `NULL`, analyzes
  all measure columns.

- monomer_mw:

  Expected monomer molecular weight in Da. Required for species
  assignment. Typical range: 10,000 - 1,000,000 Da for proteins.

- peak_detection:

  Method for peak detection:

  - `"auto"` (default): Automatic peak detection using derivative
    analysis

  - `"manual"`: Use peaks specified in `peaks` argument

- peaks:

  For manual mode, a list or data frame with peak definitions. Each peak
  should have `start` and `end` retention times.

- species:

  Character vector of species to identify. Default includes `"monomer"`,
  `"dimer"`, `"trimer"`, `"hmw"`, `"lmw"`.

- mw_tolerance:

  Tolerance for MW-based species assignment as a fraction. Default is
  0.15 (15%). A peak is assigned to "dimer" if its MW is within 15% of
  2x the monomer MW.

- mw_column:

  Optional name of a molecular weight measure column (from light
  scattering or a calibration). If provided, uses MW for species
  assignment; otherwise uses retention time patterns.

- min_area_pct:

  Minimum peak area percentage to report. Peaks below this threshold are
  grouped into "other". Default is 0.1 (0.1%).

- output_prefix:

  Prefix for output columns. Default is `"oligo_"`.

- role:

  Role for generated columns.

- trained:

  Logical indicating if the step has been trained.

- skip:

  Logical. Should the step be skipped when baking?

- id:

  Unique step identifier.

- mw_scale:

  Scale of `mw_column`: `"log10"` or `"absolute"` (g/mol). The default
  `NULL` uses the scale recorded by the step that made the column. A
  column without a record is read as g/mol.

## Value

An updated recipe with new columns:

- oligo_monomer_pct:

  Percent monomer

- oligo_dimer_pct:

  Percent dimer

- oligo_trimer_pct:

  Percent trimer

- oligo_hmw_pct:

  Percent high molecular weight (\> trimer)

- oligo_lmw_pct:

  Percent low molecular weight (fragments)

- oligo_species_count:

  Number of detected species

- oligo_monomer_mw:

  Observed monomer MW (if mw_column provided)

- oligo_dimer_mw:

  Observed dimer MW (if mw_column provided)

## Details

This step extends
[`step_sec_aggregates()`](https://jameshwade.github.io/measure.sec/reference/step_sec_aggregates.md)
by providing detailed species identification rather than just
HMWS/monomer/LMWS classification.

**Species Assignment:**

- Monomer: MW within `mw_tolerance` of `monomer_mw`

- Dimer: MW within `mw_tolerance` of 2x `monomer_mw`

- Trimer: MW within `mw_tolerance` of 3x `monomer_mw`

- HMW: MW \> 3x `monomer_mw`

- LMW: MW \< `monomer_mw` (fragments, clips)

**Peak Detection:**

When using `"auto"` detection, peaks are identified using:

1.  Averaging, over more points when the trace is noisier

2.  Local maxima that rise above the valleys beside them by more than
    the noise can explain

3.  Peak boundaries at the baseline or at the valley between two peaks

Baseline noise keeps its sign during integration, so it cancels instead
of adding area. Rows without a detectable peak give `NA`.

A small peak can only be found if it stands out from the noise. In
simulated traces, a 5% HMW peak was always found with random noise at 1%
of the main peak height. At 3% noise it was missed in about one trace in
six when sampled about 35 points across the half-height width. A missed
peak reports no HMW. Detector filtering that makes neighbouring readings
move together lowers the sensitivity further. Use
`peak_detection = "manual"` for small known species.

**Without MW Data:**

If no MW column is available, species are assigned based on retention
time:

- Largest peak is assumed to be monomer

- Earlier-eluting peaks are HMW/oligomers. They cannot be identified as
  dimer or trimer, so those percentages are `NA`

- Later-eluting peaks are LMW/fragments

## Note

For best results:

- Provide `monomer_mw` for accurate species assignment

- Use with MALS/LALS data for MW-based assignment

- Ensure good chromatographic resolution between species

## See also

[`step_sec_aggregates()`](https://jameshwade.github.io/measure.sec/reference/step_sec_aggregates.md)
for simpler HMWS/monomer/LMWS analysis

Other sec-protein:
[`step_sec_aggregates()`](https://jameshwade.github.io/measure.sec/reference/step_sec_aggregates.md),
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

# Without molecular weights, the species that elute before the monomer cannot
# be told apart
rec |>
  step_sec_oligomer(monomer_mw = 150000) |>
  prep() |>
  bake(new_data = NULL) |>
  dplyr::select(dplyr::starts_with("oligo_"))
#> Warning: No MW column available; using retention time patterns for species assignment.
#> ℹ Largest peak assumed to be monomer.
#> ℹ Earlier-eluting peaks assigned as HMW, later as LMW.
#> ℹ For accurate assignment, provide `mw_column` from MALS/LALS.
#> # A tibble: 1 × 6
#>   oligo_monomer_pct oligo_dimer_pct oligo_trimer_pct oligo_hmw_pct oligo_lmw_pct
#>               <dbl>           <dbl>            <dbl>         <dbl>         <dbl>
#> 1              94.1              NA               NA          4.95         0.968
#> # ℹ 1 more variable: oligo_species_count <int>

# With molecular weights. They come from a calibration here, and can also come
# from light scattering
standards <- data.frame(
  retention = c(12.4, 14.2, 16.0, 18.9),
  log_mw = log10(c(600000, 300000, 150000, 50000))
)
rec |>
  step_sec_conventional_cal(
    standards = standards,
    fit_type = "linear",
    extrapolation = "linear"
  ) |>
  step_sec_oligomer(monomer_mw = 150000, mw_column = "mw") |>
  prep() |>
  bake(new_data = NULL) |>
  dplyr::select(dplyr::starts_with("oligo_") & dplyr::ends_with("_pct"))
#> # A tibble: 1 × 5
#>   oligo_monomer_pct oligo_dimer_pct oligo_trimer_pct oligo_hmw_pct oligo_lmw_pct
#>               <dbl>           <dbl>            <dbl>         <dbl>         <dbl>
#> 1              94.1            3.48                0          1.46         0.968
```
