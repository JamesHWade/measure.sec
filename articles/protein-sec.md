# Protein SEC Analysis

## Scope

This vignette demonstrates area-based protein SEC summaries with
`sec_protein`, a synthetic dataset of monoclonal-antibody-like
chromatograms. The embedded component percentages and nominal species
sizes describe the dataset’s simulation. They are not experimental
measurements or acceptance criteria.

The dataset does not include protein calibration standards. Its nominal
masses are approximately 600 kDa for HMW aggregates, 300 kDa for dimers,
150 kDa for monomer, and 50 kDa for fragments. These values are
generation assumptions, not MW estimates recovered from the plotted
signal. A polystyrene calibration curve should not be used to assign
protein MW.

## View the synthetic chromatograms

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
library(ggplot2)
library(tidyr)
```

``` r

data(sec_protein, package = "measure.sec")

chromatograms <- sec_protein |>
  filter(sample_id %in% c("mAb-Reference", "mAb-Stressed-2")) |>
  group_by(sample_id) |>
  mutate(relative_uv = uv_280_signal / max(uv_280_signal, na.rm = TRUE)) |>
  ungroup()

sample_metadata <- sec_protein |>
  distinct(sample_id, description, monomer_pct, dimer_pct, hmw_pct, fragment_pct)

sample_metadata
#> # A tibble: 5 × 6
#>   sample_id       description         monomer_pct dimer_pct hmw_pct fragment_pct
#>   <chr>           <chr>                     <dbl>     <dbl>   <dbl>        <dbl>
#> 1 mAb-Reference   Reference standard         98.5       1       0.3          0.2
#> 2 mAb-Stressed-1  Heat stress 40C 1wk        94         3.5     1.5          1  
#> 3 mAb-Stressed-2  Heat stress 40C 2wk        88         6       4            2  
#> 4 mAb-Aged        12 month stability         96         2.5     1            0.5
#> 5 mAb-Freeze-Thaw 5x freeze-thaw             95.5       2       2            0.5
```

The chart scales each trace to its own maximum to compare peak positions
and shapes. Its y-axis stops at 8% of the main peak, because the other
species are too small to see at full height. The normalized signal is
not an estimate of species percentage.

``` r

main_peak <- c(15.1, 17.4)

ggplot(
  chromatograms,
  aes(x = elution_time, y = relative_uv, colour = sample_id)
) +
  geom_vline(xintercept = main_peak, linetype = "dashed", colour = "grey45") +
  geom_line(linewidth = 0.65) +
  coord_cartesian(xlim = c(10, 22), ylim = c(0, 0.08)) +
  scale_colour_manual(
    values = c("mAb-Reference" = "#2E86AB", "mAb-Stressed-2" = "#A23B72")
  ) +
  labs(
    x = "Elution time (min)",
    y = "Relative UV 280 nm signal (maximum = 1)",
    colour = "Synthetic sample"
  ) +
  theme_measure_sec()
```

![Line chart of UV 280 nm signal normalized to each synthetic sample's
own maximum, with the y-axis cut at 8 percent. Both traces run off the
top at the main peak near 16 minutes. The mAb-Stressed-2 trace has clear
smaller peaks near 12.4, 14.2 and 18.9 minutes. In mAb-Reference the
same peaks are much smaller. Dashed vertical lines at 15.1 and 17.4
minutes stand on the baseline on either side of the main
peak.](protein-sec_files/figure-html/chromatogram-comparison-1.png)

Synthetic UV 280 nm traces for the reference and heat-stressed samples,
each divided by its own maximum signal. The y-axis stops at 8% of the
main peak near 16 minutes. Dashed lines mark the limits used for the
main peak below.

## Area-based aggregate summary

[`step_sec_aggregates()`](https://jameshwade.github.io/measure.sec/reference/step_sec_aggregates.md)
divides the baseline-corrected signal into HMW, main-peak, and LMW
regions. This example supplies the limits of the main peak, read from
the baseline on either side of it in the chart above.

Without limits, the step starts and ends the main peak where the signal
falls to 5% of the peak’s height. The tails beyond those points then
count as HMW and LMW area. For a symmetric peak that is about 0.7% of
the main peak on each side, which matters when the aggregates are only
1% of the sample.

``` r

rec_aggregates <- recipe(
  uv_280_signal + elution_time ~ sample_id,
  data = sec_protein
) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    uv_280_signal,
    location = vars(elution_time),
    col_name = "uv"
  ) |>
  step_sec_baseline(measures = "uv") |>
  step_sec_aggregates(
    measures = "uv",
    monomer_start = main_peak[1],
    monomer_end = main_peak[2],
    method = "manual"
  )

result_aggregates <- prep(rec_aggregates) |>
  bake(new_data = NULL)

result_aggregates |>
  select(sample_id, purity_hmws, purity_monomer, purity_lmws) |>
  left_join(
    sample_metadata |>
      transmute(
        sample_id,
        listed_hmws = hmw_pct + dimer_pct,
        listed_monomer = monomer_pct,
        listed_lmws = fragment_pct
      ),
    by = "sample_id"
  ) |>
  knitr::kable(digits = 1)
```

| sample_id | purity_hmws | purity_monomer | purity_lmws | listed_hmws | listed_monomer | listed_lmws |
|:---|---:|---:|---:|---:|---:|---:|
| mAb-Reference | 1.3 | 98.5 | 0.2 | 1.3 | 98.5 | 0.2 |
| mAb-Stressed-1 | 5.0 | 94.1 | 1.0 | 5.0 | 94.0 | 1.0 |
| mAb-Stressed-2 | 10.0 | 88.0 | 2.0 | 10.0 | 88.0 | 2.0 |
| mAb-Aged | 3.5 | 96.1 | 0.5 | 3.5 | 96.0 | 0.5 |
| mAb-Freeze-Thaw | 4.0 | 95.4 | 0.5 | 4.0 | 95.5 | 0.5 |

The dataset was made with the listed percentages as peak areas, so the
calculated values should come back close to them. The HMW region holds
both the dimer and the larger aggregates.

## Protein summary with `step_sec_protein()`

With `include_oligomer = FALSE`, the step returns three area partitions.
The output is useful for reviewing the main-peak and surrounding signal
areas; it does not produce a calibrated molecular-weight distribution.

``` r

rec_protein <- recipe(
  uv_280_signal + elution_time ~ sample_id,
  data = sec_protein
) |>
  update_role(sample_id, new_role = "id") |>
  step_measure_input_long(
    uv_280_signal,
    location = vars(elution_time),
    col_name = "uv"
  ) |>
  step_sec_protein(
    measures = "uv",
    type = "native",
    monomer_start = main_peak[1],
    monomer_end = main_peak[2],
    baseline_method = "linear",
    include_oligomer = FALSE
  )

result_protein <- prep(rec_protein) |>
  bake(new_data = NULL)

result_protein |>
  select(sample_id, protein_hmws_pct, protein_monomer_pct, protein_lmws_pct)
#> # A tibble: 5 × 4
#>   sample_id       protein_hmws_pct protein_monomer_pct protein_lmws_pct
#>   <chr>                      <dbl>               <dbl>            <dbl>
#> 1 mAb-Reference               1.20                98.6            0.223
#> 2 mAb-Stressed-1              4.93                94.1            1.00 
#> 3 mAb-Stressed-2              9.95                88.0            2.02 
#> 4 mAb-Aged                    3.42                96.1            0.500
#> 5 mAb-Freeze-Thaw             3.99                95.4            0.589
```

``` r

protein_fraction_data <- result_protein |>
  select(sample_id, protein_hmws_pct, protein_monomer_pct, protein_lmws_pct) |>
  pivot_longer(
    cols = starts_with("protein_"),
    names_to = "region",
    values_to = "percent"
  ) |>
  mutate(
    region = recode(
      region,
      protein_hmws_pct = "HMW area",
      protein_monomer_pct = "Main-peak area",
      protein_lmws_pct = "LMW area"
    ),
    sample_id = factor(sample_id, levels = unique(sec_protein$sample_id))
  )

ggplot(protein_fraction_data, aes(x = sample_id, y = percent)) +
  geom_point(
    aes(colour = region),
    size = 2.2,
    na.rm = TRUE
  ) +
  facet_wrap(~region, ncol = 1, scales = "free_y") +
  scale_colour_manual(
    values = c(
      "HMW area" = "#A23B72",
      "Main-peak area" = "#2E86AB",
      "LMW area" = "#3B7A57"
    ),
    guide = "none"
  ) +
  labs(
    x = "Synthetic sample",
    y = "Area percentage (%)"
  ) +
  theme_measure_sec() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
```

![Faceted dot chart of sample ID versus area percentage, with separate
panels for HMW, main peak, and LMW signal. Each point is the value
returned by \`step_sec_protein()\` for one of the five synthetic
samples. The panels use separate vertical scales; missing values, if
present, are left unplotted rather than treated as
zero.](protein-sec_files/figure-html/protein-fractions-1.png)

HMW, main-peak, and LMW area percentages returned by
[`step_sec_protein()`](https://jameshwade.github.io/measure.sec/reference/step_sec_protein.md)
for each synthetic sample. Each panel uses its own vertical scale to
keep the smaller fractions legible.

The provided `monomer_pct`, `dimer_pct`, `hmw_pct`, and `fragment_pct`
columns are simulation metadata, not outputs from the recipes above. A
real sample has no such columns to compare with.

## Standards and mass assignment

The package’s `sec_triple_detect` example includes polystyrene
standards, not protein standards.
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
fits a polymer-specific curve; its output should not be transferred to
these protein traces. The
[`step_sec_protein()`](https://jameshwade.github.io/measure.sec/reference/step_sec_protein.md)
workflow above reports area regions and does not supply a
protein-standard MW calibration.

For a protein-specific MW estimate, use appropriate protein standards or
a validated method with the calibration information required for that
method. The examples here do not establish suitability or product
specifications.

## See also

- [Getting
  started](https://jameshwade.github.io/measure.sec/articles/getting-started.md)
  — basic SEC workflow
- [System
  suitability](https://jameshwade.github.io/measure.sec/articles/system-suitability.md)
  — QC calculations and limits
- [Multi-detector
  SEC](https://jameshwade.github.io/measure.sec/articles/triple-detection.md)
  — detector processing and limits
- [Exporting
  results](https://jameshwade.github.io/measure.sec/articles/exporting-results.md)
  — tables and files

## Session info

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
#> [1] tidyr_1.3.2            ggplot2_4.0.5          measure.sec_0.0.0.9000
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
#> [67] R6_2.6.1            systemfonts_1.3.6   fs_2.1.0
```
