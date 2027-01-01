# Fit SEC-MALS Conformation Scaling Plot (log Rg vs log Mw)

Fits the power-law conformation relation \\R_g = k M^\nu\\ across
trusted elution slices of a MALS or triple-detection run, returning the
Flory scaling exponent \\\nu\\, its 95% confidence interval, goodness of
fit, and physical conformation classification.

## Usage

``` r
measure_sec_conformation(
  data,
  mw_col = "mw_mals",
  rg_col = "rg_mals",
  concentration_col = NULL,
  min_rg = 10
)
```

## Arguments

- data:

  Baked data frame containing molecular-weight and radius-of- gyration
  measure columns (and optional concentration column for slice
  weighting).

- mw_col:

  Name of the molecular-weight measure column, in g/mol. A log10 column
  from a calibration step is converted.

- rg_col:

  Name of the radius-of-gyration measure column (nm).

- concentration_col:

  Optional name of the concentration measure column used to weight
  slices by mass. When `NULL`, slices are weighted equally.

- min_rg:

  Minimum finite `Rg` (in nm) included in the regression. Default is
  `10` nm (below ~10 nm MALS angular dissymmetry is weak).

## Value

A tibble of class `sec_conformation` (one row per injection) with
columns `slope` (\\\nu\\), `slope_se`, `ci_low`, `ci_high`, `intercept`,
`r_squared`, `n_slices`, `mw_range`, `rg_range`, and `regime`.

## Details

Standard physical interpretation of the conformation scaling exponent
\\\nu = d\log\_{10}(R_g)/d\log\_{10}(M)\\:

- \\\nu \approx 0.33\\: compact sphere / globular protein

- \\0.40 \le \nu \< 0.48\\: branched or compact coil

- \\0.48 \le \nu \le 0.65\\: flexible random coil (0.50 theta, 0.588
  good solvent)

- \\0.65 \< \nu \le 0.85\\: semiflexible / extended chain

- \\\nu \> 0.85\\: rigid rod

## See also

[`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md),
[`plot_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_conformation.md)

Other sec-polymer:
[`measure_branching_frequency()`](https://jameshwade.github.io/measure.sec/reference/measure_branching_frequency.md),
[`measure_branching_index()`](https://jameshwade.github.io/measure.sec/reference/measure_branching_index.md),
[`measure_branching_model_comparison()`](https://jameshwade.github.io/measure.sec/reference/measure_branching_model_comparison.md),
[`measure_conformation_data()`](https://jameshwade.github.io/measure.sec/reference/measure_conformation_data.md),
[`measure_mh_parameters()`](https://jameshwade.github.io/measure.sec/reference/measure_mh_parameters.md),
[`measure_rg_mw_scaling()`](https://jameshwade.github.io/measure.sec/reference/measure_rg_mw_scaling.md)
