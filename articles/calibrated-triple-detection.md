# Calibrated triple detection: RI, light scattering and viscometer

Triple detection gives an absolute molecular weight, an intrinsic
viscosity and a molecular size at each point of a chromatogram, without
a column calibration. It needs four things that this article covers in
order: detector constants, delays between detectors, equal peak widths,
and a correction for large molecules.

All data below are **simulated**, so the right answers are known. The
two injections are a narrow standard of 90,000 g/mol and a broad sample
of 500,000 g/mol. The signals carry noise of 0.2% of peak height.

``` r

library(measure)
library(measure.sec)
library(recipes)
library(dplyr)
library(ggplot2)
```

``` r

volume <- seq(8, 20, by = 0.01)
optics <- list(n0 = 1.405, dn_dc = 0.185, nm = 670)

simulate_run <- function(id, mw, dispersity) {
  molar_mass <- 10^(12.2 - 0.55 * volume)
  s <- sqrt(log(dispersity))
  conc <- 2e-4 * # 0.2 mg injected; concentration in g/mL
    dnorm(log(molar_mass), log(mw) - s^2 / 2, s) *
    0.55 *
    log(10)
  viscosity <- 0.0141 * molar_mass^0.7 # mL/g, polystyrene in THF
  size <- 0.0121e-7 * molar_mass^0.595 # cm, a separate empirical law

  k <- 4 * pi^2 * optics$n0^2 * optics$dn_dc^2 /
    (6.02214076e23 * (optics$nm * 1e-7)^4)
  scatter <- function(angle) {
    x <- (4 * pi * optics$n0 / (optics$nm * 1e-7) * sin(angle * pi / 360) * size)^2
    k * conc * molar_mass * 2 * (exp(-x) - 1 + x) / x^2
  }
  # Each cell sits at its own volume and broadens the peak by its own amount.
  observe <- function(signal, delay, sigma, constant) {
    kernel <- dnorm(seq(-0.5, 0.5, by = 0.01), sd = sigma)
    padded <- c(rep(0, 50), signal, rep(0, 50))
    blurred <- stats::filter(padded, kernel / sum(kernel))[51:(50 + length(volume))]
    moved <- approx(volume + delay, blurred, volume, rule = 2)$y / constant
    moved + rnorm(length(moved), sd = 0.002 * max(moved))
  }
  inlet <- 5000
  specific <- viscosity * conc + (viscosity * conc)^2 / 3
  tibble(
    sample_id = id,
    volume = volume,
    ri = observe(conc * optics$dn_dc, 0, 0.05, 3.1e-3),
    rals = observe(scatter(90), -0.10, 0.03, 2.2e-5),
    lals = observe(scatter(7), -0.10, 0.03, 4.0e-5),
    dp = observe(specific * inlet / (4 + 2 * specific), 0.20, 0.07, 1.3),
    ip = inlet
  )
}

set.seed(20)
raw <- bind_rows(
  simulate_run("standard", 9e4, 1.03),
  simulate_run("sample", 5e5, 2)
)
```

The detectors see the same peak at different volumes. For the broad
sample the scattering peak is also shifted because it follows molecular
weight.

``` r

raw |>
  tidyr::pivot_longer(c(ri, rals, dp), names_to = "detector") |>
  group_by(sample_id, detector) |>
  mutate(value = value / max(value)) |>
  ggplot(aes(volume, value, colour = detector, linetype = detector)) +
  geom_line() +
  facet_wrap(~ factor(sample_id, c("standard", "sample")), nrow = 2) +
  labs(x = "Elution volume (mL)", y = "Signal / maximum", colour = NULL, linetype = NULL) +
  theme_minimal()
```

![Two stacked line charts of scaled detector signal against elution
volume in mL. In the narrow standard, right-angle scattering peaks
slightly before refractive index and viscosity slightly after. In the
broad sample the peaks are wider and scattering leads by much
more.](calibrated-triple-detection_files/figure-html/raw-plot-1.png)

Simulated raw signals, each scaled to its own maximum. The offset
between detectors is visible in the narrow standard; in the broad sample
scattering also leads because it weights heavy molecules.

## Calibrate the detectors

Bring both injections through the same first steps: baseline, then
specific viscosity from the two viscometer pressures.

``` r

wide <- raw |>
  group_by(sample_id) |>
  summarise(across(ri:ip, \(y) {
    list(new_measure_tbl(location = volume, value = y))
  })) |>
  mutate(across(ri:ip, \(x) new_measure_list(x)))

start <- function(data) {
  recipe(~., data = data) |>
    update_role(sample_id, new_role = "id") |>
    step_sec_baseline(measures = c("ri", "rals", "lals", "dp")) |>
    step_sec_viscometer(dp_col = "dp", ip_col = "ip")
}

standard <- start(filter(wide, sample_id == "standard")) |>
  prep() |>
  bake(new_data = NULL)
```

Give
[`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md)
what the certificate and the method state about the standard.
`log_mw_slope` is the slope of your column calibration. With it, the
small lead of the scattering peak that comes from the dispersity of the
standard is not mistaken for a delay.

``` r

detectors <- measure_sec_detector_calibration(
  standard,
  ri_col = "ri",
  scattering_cols = c(rals = "rals", lals = "lals"),
  visc_col = "specific_visc",
  injection_mass = 0.2,
  mw = 9e4,
  dispersity = 1.03,
  intrinsic_visc = 0.0141 * 9e4^0.7 / 100,
  dn_dc = optics$dn_dc,
  log_mw_slope = 0.55,
  solvent_ri = optics$n0,
  laser_wavelength = optics$nm
)
detectors
#> SEC detector calibration from a standard of 90,000 g/mol
#> Constants:
#>    ri           0.0030985 
#>    rals         2.1976e-05 
#>    lals         3.9934e-05 
#>    viscometer   1.3061 
#> Against the refractive index detector:
#> # A tibble: 3 × 4
#>   detector      delay_volume broadening  misfit
#>   <chr>                <dbl>      <dbl>   <dbl>
#> 1 rals               -0.0996    -0.0398 0.00217
#> 2 lals               -0.0999    -0.0390 0.00219
#> 3 specific_visc       0.200      0.0485 0.00200
```

The simulation used constants of 0.0031, 2.2e-5, 4.0e-5 and 1.3, delays
of -0.10 and 0.20 mL, and extra widths of -0.04 and 0.049 mL.

## Measure a sample

``` r

result <- start(filter(wide, sample_id == "sample")) |>
  step_sec_detector_delay(
    reference = "ri",
    targets = names(detectors$delay_volumes),
    delay_volumes = detectors$delay_volumes,
    elution_units = "mL",
    method = "interpolate"
  ) |>
  step_sec_detector_broadening(broadening = detectors$broadening) |>
  step_sec_ri(
    measures = "ri",
    dn_dc = optics$dn_dc,
    instrument_constant = detectors$constants[["ri"]]
  ) |>
  step_sec_integration_window(measures = "ri") |>
  step_sec_triple_detection(
    scattering_cols = c(rals = "rals", lals = "lals"),
    dn_dc = optics$dn_dc,
    calibration_constants = detectors$constants,
    solvent_ri = optics$n0,
    laser_wavelength = optics$nm
  ) |>
  step_sec_mw_averages(measures = "ri", mw_col = "mw_triple") |>
  prep() |>
  bake(new_data = NULL)
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.

select(result, starts_with("mw_m"), mw_dispersity)
#> # A tibble: 1 × 5
#>     mw_mn   mw_mw   mw_mz   mw_mp mw_dispersity
#>     <dbl>   <dbl>   <dbl>   <dbl>         <dbl>
#> 1 251664. 499580. 986248. 355954.          1.99
result$.triple_detection[[1]]
#> # A tibble: 1 × 9
#>   mw_area mz_area iv_area mw_by_angle form_factor_min measured_start
#>     <dbl>   <dbl>   <dbl> <list>                <dbl>          <dbl>
#> 1 498517. 977155.    1.29 <dbl [2]>             0.411           10.1
#> # ℹ 3 more variables: measured_end <dbl>, extrapolated_mass <dbl>,
#> #   extrapolated_iv <dbl>
```

The sample was simulated with Mw 500,000 and a dispersity of 2. Compare
`mw_area` with `mw_mw`. The first is a ratio of peak areas and does not
depend on delays; if the two differ by more than a few percent, check
delays, widths and baselines.

``` r

slices <- tibble(
  volume = result$mw_triple[[1]]$location,
  mw = result$mw_triple[[1]]$value,
  iv = result$intrinsic_visc[[1]]$value,
  conc = result$ri[[1]]$value
) |>
  filter(!is.na(mw))

ggplot(slices, aes(volume, mw)) +
  geom_area(
    aes(y = 10^(3.5 + 2.5 * pmax(conc, 0) / max(conc))),
    fill = "grey85"
  ) +
  geom_point(size = 0.6, colour = "#1F5FA8") +
  geom_line(aes(y = 10^(12.2 - 0.55 * volume)), linetype = "dashed") +
  scale_y_log10() +
  coord_cartesian(ylim = c(10^3.5, 10^7.5)) +
  labs(x = "Elution volume (mL)", y = "Molecular weight (g/mol)") +
  theme_minimal()
```

![Scatter chart of molecular weight on a log scale against elution
volume in mL. The calculated values lie on the dashed true line across
the grey concentration peak and level off slightly at its late end,
where they are
extrapolated.](calibrated-triple-detection_files/figure-html/result-plot-1.png)

Molecular weight of the simulated sample at each elution volume (points)
over its concentration curve (grey, scaled). The dashed line is the true
relation.

## Why the viscometer matters for light scattering

A coil larger than about 10 nm scatters less at 90 degrees than its
molecular weight implies. The same data without the size correction show
the effect:

``` r

plain <- result |>
  recipe(~., data = _) |>
  step_sec_rals(
    measures = "rals",
    concentration_col = "ri",
    dn_dc = optics$dn_dc,
    solvent_ri = optics$n0,
    laser_wavelength = optics$nm,
    calibration_constant = detectors$constants[["rals"]],
    output_mw = "mw_plain"
  ) |>
  step_sec_mw_averages(
    measures = "ri",
    mw_col = "mw_plain",
    prefix = "plain_"
  ) |>
  prep() |>
  bake(new_data = NULL)
#> Warning: Negative concentration values were clipped to zero for molecular-weight
#> calculations.

c(
  true = 5e5,
  corrected = result$mw_mw,
  `90 degrees only` = plain$plain_mw
)
#>            true       corrected 90 degrees only 
#>        500000.0        499580.1        411639.2
```

## Limits

- The size correction assumes flexible, linear or lightly branched
  chains. For compact, rigid or very large molecules rely on the low
  angle.
- With only the 90-degree angle, molecular weight above about 1 million
  depends on the assumed Flory constant. In simulations with an
  independent size law, Mw was about 10% low at 2 million.
- Mn and Mz depend on the ends of the peak, where one detector is always
  weak. The step fills those ends from the trend and warns when more
  than 10% of the mass depends on it.
- An error in the standard’s mass, dn/dc or molecular weight passes
  straight into every result. Check with a second standard.
- With two angles, the step reports the molecular weight from each one
  and warns when they differ by more than 10%. Find the cause before
  using the averages.
- The data here are simulated. The package has also been compared with
  [measured dextran
  runs](https://github.com/JamesHWade/measure.sec/tree/main/tools/triple-detection-reference)
  from four sessions on one OMNISEC system. Each was calibrated on a
  pullulan injected the same night. Mw was within 2% and intrinsic
  viscosity within 1.6% of OMNISEC’s own results, and Mw within 5% of
  the dextran’s nominal 68,000 g/mol. Those runs used only the 90-degree
  angle, and the chains were too small to test the size correction.
- On another public OmniSEC run, of a broad hydroxyethylcellulose,
  calibrated on a pullulan measured eight months earlier, Mw came out
  13% below the reported value and the two angles differed by 13%.
  Confirm the method on your instrument with a certified reference
  polymer.
