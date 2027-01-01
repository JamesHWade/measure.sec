# Changelog

## measure.sec 0.0.0.9000

- [`step_sec_peaks_detect()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_detect.md)
  no longer passes on a warning about a “k-d tree” from R’s smoothing
  function. Shorter chromatograms gave it often, and it did not matter
  for the result
  ([\#204](https://github.com/JamesHWade/measure.sec/issues/204)).

- [`step_sec_oligomer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_oligomer.md)
  and
  [`measure_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_conformation.md)
  now read log10 molecular weights, which is what
  [`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
  returns by default. They used to take them for g/mol without a
  warning. A sample with 94% monomer was reported as 0% monomer and 100%
  fragments, and a random coil as a rigid rod. If you already used
  `log_output = FALSE` or a light scattering column, results do not
  change
  ([\#200](https://github.com/JamesHWade/measure.sec/issues/200)).

  [`step_sec_oligomer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_oligomer.md)
  has a new argument, `mw_scale`, for columns that do not record their
  scale. It stops with an error when such a column cannot be in g/mol,
  or when it comes from an uncalibrated detector.

- [`plot_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_conformation.md)
  can be printed when you give it a `compare_linear` reference. It used
  to stop with an error about a missing `source` column
  ([\#201](https://github.com/JamesHWade/measure.sec/issues/201)).

- [`step_sec_peaks_detect()`](https://jameshwade.github.io/measure.sec/reference/step_sec_peaks_detect.md)
  no longer misses clear peaks. Noise on the baseline used to fill a
  limit of 50 peaks before the search reached the real one, so 41 of the
  58 bundled chromatograms came back empty. All 58 now return their main
  peak ([\#199](https://github.com/JamesHWade/measure.sec/issues/199)).

  Detected peaks can change in three other ways:

  - Noise no longer splits one peak into several. Two peaks are now
    separate only when the dip between them is more than six times the
    noise left after smoothing and more than 0.5% of the height of the
    lower one.
  - A peak ends where the signal stops falling within one peak width, so
    its limits can be wider than before in noisy data.
  - You get a warning when `min_height` removes every peak. It is in the
    units of the signal, and the default of 1 is too high for many
    detectors.

- Steps no longer replace a column of yours without a message. When the
  data already have a column with the name of a step’s output, the step
  now stops with an error. For example,
  [`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
  used to overwrite an existing `mw` column, and
  [`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md)
  overwrote `rg` and `intrinsic_visc`. Choose another output name, or
  rename your column. This applies to every step with an argument such
  as `output_col` or `output_mw`
  ([\#194](https://github.com/JamesHWade/measure.sec/issues/194)).

- [`step_sec_aggregates()`](https://jameshwade.github.io/measure.sec/reference/step_sec_aggregates.md)
  and
  [`step_sec_protein()`](https://jameshwade.github.io/measure.sec/reference/step_sec_protein.md)
  no longer count the monomer’s own tails as aggregates and fragments
  when they choose its limits. They used to end the monomer at 5% of its
  height, which added about 0.7 percentage points to each side. A sample
  with 1.3% aggregates was reported as 2.0%. The limits are now at the
  baseline, or at the valley before the next peak. Percentages will
  change wherever you did not set both `monomer_start` and `monomer_end`
  ([\#186](https://github.com/JamesHWade/measure.sec/issues/186)).

  An aggregate that only shows as a shoulder has no valley, so it counts
  as monomer. Both steps now warn when the main peak is wide enough at
  its base to hold one.

  If you set only one of the two limits, it is now used. It used to be
  replaced by an automatic limit without a message.

- `sec_protein` and `sec_system_suitability` now match the values listed
  beside them. In `sec_protein` all species used to merge into one peak
  nearly 4 minutes wide. The HMW, dimer, monomer and fragment peaks are
  now separate, and their areas are the listed percentages. Noise is ten
  times lower, so that a 0.2% fragment shows. `sec_system_suitability`
  used to give about 150 plates where it listed 45,000. Plate count,
  asymmetry and resolution measured on the traces now agree with the
  `expected_*` columns
  ([\#184](https://github.com/JamesHWade/measure.sec/issues/184)).

- `sec_copolymer` and `sec_branched` now match the values listed beside
  them. The peaks used to fill most of the run. The copolymers now give
  Mn and Mw within 2% when calibrated on `sec_ps_standards`. In
  `sec_branched`, the MALS and viscometer signals now follow the
  molecular weight in each slice. Branched samples and stars elute where
  a linear chain of the same hydrodynamic volume does
  ([\#184](https://github.com/JamesHWade/measure.sec/issues/184)).

- `sec_raw_standards`, `sec_raw_unknowns` and `sec_raw_multidetector`
  now match the molecular weights listed beside them. The peaks were 8
  to 12 minutes wide, so the standards gave a calibration with an R² of
  0.83 and every unknown came out near 135,000. The standards now fit
  within 0.2%, and Mn and Mw of the unknowns are within 2% when they
  elute between the standards. `true_mz` is now the value of the trace,
  and the bimodal sample has assigned averages. The MALS signal of
  `sec_raw_multidetector` is ten times larger. The calibration and
  triple detection tutorials are rewritten for the new data
  ([\#184](https://github.com/JamesHWade/measure.sec/issues/184)).

- The traces in `sec_triple_detect` now match the molecular weights
  listed beside them. The peaks were 5 to 28 times too wide, so Mn came
  out about 70% to 99.9% too low. Mn and Mw over the peak are now within
  1% of the listed values when calibrated on `sec_ps_standards`. The
  detector delays had the wrong sign and now match
  [`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md).
  Results you calculated from this dataset will change
  ([\#180](https://github.com/JamesHWade/measure.sec/issues/180)).

- [`step_sec_flow_marker()`](https://jameshwade.github.io/measure.sec/reference/step_sec_flow_marker.md)
  now works with the steps that follow it. It used to drop the measure
  column class, so a later
  [`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
  or
  [`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md)
  stopped with an error.

- [`plot_sec_mwd()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_mwd.md),
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  [`plot_sec()`](https://jameshwade.github.io/measure.sec/reference/plot_sec.md)
  and
  [`measure_sec_compare()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_compare.md)
  now draw molecular weight distributions from the detector signal.
  Without `concentration_col`,
  [`plot_sec_mwd()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_mwd.md)
  used to give every slice equal weight, so all samples on one
  calibration looked the same. Plots now also accept the log10 molecular
  weights that
  [`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
  returns by default, including in
  [`plot_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_conformation.md)
  and
  [`plot_sec_composition()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_composition.md).
  Plotting a distribution without a signal column is now an error.
  [`measure_sec_compare()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_compare.md)
  also works when given only data frames
  ([\#156](https://github.com/JamesHWade/measure.sec/issues/156)).

- [`measure_sec_report()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_report.md)
  renders the standard and detailed reports again, and the QC report
  includes its chromatogram and calibration plots. The data did not
  survive being passed to Quarto. Chromatograms in reports now show
  detector signals only, and a partial `specs` list keeps the defaults
  for the rest
  ([\#157](https://github.com/JamesHWade/measure.sec/issues/157)).

- Triple detection has been compared with measured data. For dextran
  runs from four sessions on an OMNISEC system, each calibrated on a
  pullulan injected the same night, Mw was within 2% and intrinsic
  viscosity within 1.6% of OMNISEC’s own results
  ([\#123](https://github.com/JamesHWade/measure.sec/issues/123)).

- [`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md)
  reports the molecular weight from each scattering angle (`mw_by_angle`
  in the summary) and warns when they differ by more than 10%.
  [`step_sec_viscometer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_viscometer.md)
  warns when its two pressures cannot be in the same unit.

- [`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md)
  applies the right amount of Tung’s correction. It used twice the
  coefficient, which the default `damping = 0.5` cancelled. The
  coefficient is now correct and the default is the full correction, so
  results with default settings do not change. An explicit `damping` now
  gives half the correction it used to. More `iterations` now approach
  the true peak; they used to sharpen it without limit. Prep saved
  recipes again before baking them
  ([\#144](https://github.com/JamesHWade/measure.sec/issues/144)).

- [`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
  now uses the `extrapolation`, `output_col` and `log_output` you pass
  with a saved `calibration`. It used to drop them without a message and
  use the saved values, so a call with `extrapolation = "none"` could
  still return extrapolated molecular weights. The saved values still
  apply to any argument you leave out. A `fit_type` or `standards` that
  disagrees with the saved calibration is now an error, because the
  saved curve is not fitted again
  ([\#187](https://github.com/JamesHWade/measure.sec/issues/187)).

- Calibration messages print R² where they used to print `R\u00b2`
  ([\#174](https://github.com/JamesHWade/measure.sec/issues/174)).

- [`measure_branching_index()`](https://jameshwade.github.io/measure.sec/reference/measure_branching_index.md)
  counts branch points with the Zimm-Stockmayer relation. It used a
  linear shortcut that gave less than half the branch points at g = 0.7,
  and disagreed with
  [`measure_branching_frequency()`](https://jameshwade.github.io/measure.sec/reference/measure_branching_frequency.md).
  That function no longer stops counting at 100 branch points.

- [`measure_branching_frequency()`](https://jameshwade.github.io/measure.sec/reference/measure_branching_frequency.md)
  returns `NA` with a warning where `g` is missing. `star_f` used to
  stop with an error and `comb` reported 0 branches
  ([\#146](https://github.com/JamesHWade/measure.sec/issues/146)).

- [`step_sec_oligomer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_oligomer.md),
  [`step_sec_protein()`](https://jameshwade.github.io/measure.sec/reference/step_sec_protein.md)
  and
  [`step_sec_aggregates()`](https://jameshwade.github.io/measure.sec/reference/step_sec_aggregates.md)
  no longer count baseline noise as species or area. Peaks must stand
  out from the noise, and noise keeps its sign during integration so
  that it cancels. In simulated traces with 1% noise,
  [`step_sec_oligomer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_oligomer.md)
  used to report about 20 species where there were two. The three steps
  also give the same result for elution stored in either direction.
  Traces without signal now give `NA` with a warning instead of 0%
  ([\#141](https://github.com/JamesHWade/measure.sec/issues/141)).

- [`measure_sec_column_performance()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_column_performance.md)
  calculates `resolution_per_decade` from the calibration slope and the
  peak width. It used to give the same value for any slope, for example
  28 instead of 4.9 at 0.4 decades per mL and a width of 0.3 mL
  ([\#143](https://github.com/JamesHWade/measure.sec/issues/143)).

- New
  [`step_sec_triple_detection()`](https://jameshwade.github.io/measure.sec/reference/step_sec_triple_detection.md)
  combines a concentration curve, light scattering at one or two angles
  and a viscometer. It returns molecular weight, intrinsic viscosity,
  radius of gyration and hydrodynamic radius at each slice. Viscosity
  corrects 90-degree scattering for molecular size; without that, Mw was
  18% low at 500,000 g/mol and 45% low at 2 million in simulated
  samples.

- New
  [`measure_sec_detector_calibration()`](https://jameshwade.github.io/measure.sec/reference/measure_sec_detector_calibration.md)
  derives detector constants, delay volumes and unequal peak broadening
  from one narrow standard. New
  [`step_sec_detector_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_broadening.md)
  applies the last.

- [`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md)
  no longer turns detector noise into large errors. With
  `method = "emg"`, noise of 0.01% of the peak height on a baseline
  centered on zero made the peak vanish next to spikes, without a
  warning. With `method = "tung"`, noise of 0.1% could grow to 7% at
  `sigma = 0.1` and 63% at `sigma = 0.3`. With default settings, noise
  now grows at most 2.5 times with `"tung"` and 3 times with `"emg"`.
  Without noise, results of Tung’s method change by less than 0.1% of
  the peak height while sigma is below a third of the peak’s standard
  deviation. A missing reading no longer removes its neighbors
  ([\#175](https://github.com/JamesHWade/measure.sec/issues/175)).

- `step_sec_band_broadening(method = "emg")` removes all of the
  broadening by default. It used to remove half, because `damping` was
  0.5 for this method. Mn was 2% low in a simulated peak with mild
  tailing and 8% low with strong tailing. One pass now recovers the
  position and variance of the true peak, and more `iterations` approach
  its shape. Set `damping = 0.5` for half the correction.

- [`estimate_sigma()`](https://jameshwade.github.io/measure.sec/reference/estimate_sigma.md)
  says when it did not use the Gaussian fit. If the fit does not
  converge, it now returns the width at half maximum with a warning, and
  `method` is `"fwhm"`. It used to return the last trial value as a
  Gaussian fit. An exact peak no longer gives a warning
  ([\#134](https://github.com/JamesHWade/measure.sec/issues/134)).

- [`step_sec_band_broadening()`](https://jameshwade.github.io/measure.sec/reference/step_sec_band_broadening.md)
  warns about clipping when the clipped values add more than 1% to the
  peak area. It used to count points, so near-zero tails set it off even
  when the correction was exact
  ([\#134](https://github.com/JamesHWade/measure.sec/issues/134)).

- [`step_sec_lals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_lals.md),
  [`step_sec_rals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_rals.md)
  and
  [`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md)
  now give a molecular weight across the whole integration window. They
  used to leave weak slices missing, and
  [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
  then stopped with an error. Weak slices follow the trend of the
  trusted ones; set `tails = "none"` to leave them missing. The steps
  warn when more than 10% of the mass depends on the trend.

- [`step_sec_broad_standard()`](https://jameshwade.github.io/measure.sec/reference/step_sec_broad_standard.md)
  rejects `fit_type = "quadratic"` with `method = "hamielec"`. Mn and Mw
  cannot determine three coefficients, so the molecular weights depended
  on where the optimizer started. In one simulated standard they were up
  to 27% low while the reported errors stayed below 0.01%.
  `method = "integral"` still fits a quadratic, and is more accurate for
  both curve types: its optimizer could stop early, and its cumulative
  curve was shifted by half a data point
  ([\#142](https://github.com/JamesHWade/measure.sec/issues/142)).

- [`step_sec_broad_standard()`](https://jameshwade.github.io/measure.sec/reference/step_sec_broad_standard.md)
  fits the whole peak of the standard by default. It used to leave out
  the part below 5% of the peak height, although the known Mn and Mw
  describe the whole polymer. The fitted line tilted to compensate. In a
  simulated standard with a dispersity of 2.7, molecular weights were
  21% high at one end and 14% low at the other, while the reported
  errors stayed near zero. Calibrations without an `integration_range`
  change, and their calibration range is wider. The baseline of the
  standard now matters more, so there is a warning when it is not at
  zero beside the peak, when the peak reaches the end of the trace or
  when there is more than one peak
  ([\#173](https://github.com/JamesHWade/measure.sec/issues/173)).

- [`step_sec_broad_standard()`](https://jameshwade.github.io/measure.sec/reference/step_sec_broad_standard.md)
  can no longer fit a line that rises with elution volume. A symmetric
  standard gives the same Mn and Mw either way, so nothing showed the
  error. With `method = "integral"`, development versions since
  [\#164](https://github.com/JamesHWade/measure.sec/issues/164) reversed
  the line for most standards with a dispersity below about 1.5.
  Quadratic fits could also reverse before that. The `"hamielec"` fit no
  longer stops early at a wrong line, which happened in a few simulated
  standards
  ([\#176](https://github.com/JamesHWade/measure.sec/issues/176)).

- The Mark-Houwink constants and intrinsic viscosities of the bundled
  standards are in dL/g. The documentation said mL/g.
  [`plot_sec_conformation()`](https://jameshwade.github.io/measure.sec/reference/plot_sec_conformation.md)
  now labels viscosity with the unit of the data instead of always mL/g.

- SEC windows and uncertainties now allow for detectors that filter
  their output. Neighbouring readings of such a detector move together,
  so their differences understate the noise: by 3 to 200 times in the
  fluorescence, RI, UV and FID traces examined. The window could then
  take in baseline, and the reported noise uncertainty was 20 to 140
  times too small. Noise is now also measured from how far the smoothed
  trace falls below zero.
  [`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md)
  warns when that exceeds 2.5% of the highest signal, which usually
  means the baseline correction does not fit.

- [`step_sec_flow_marker()`](https://jameshwade.github.io/measure.sec/reference/step_sec_flow_marker.md)
  finds the marker in noisy traces. With `auto_detect = TRUE`, the
  default, it could pick a noise spike: at noise of 1% of the marker
  height the correction was off by about 0.5 mL in simulated traces, and
  is now within about 0.002 mL. Marker positions are interpolated
  between readings, so corrections change slightly for clean traces too.
  A sample without a clear marker is left uncorrected with a warning
  ([\#140](https://github.com/JamesHWade/measure.sec/issues/140)).

- `step_sec_mw_averages(include_uncertainty = TRUE)` now propagates the
  covariance of the calibration fit and the detector noise. The earlier
  formula ignored that calibration error is shared between slices, which
  overstated the uncertainty of dispersity about 10-fold at a dispersity
  of 2. `calibration_error` is now optional after
  [`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md).
  Without a calibration fit the uncertainty of dispersity is `NA`.

- [`measure::measure_steps()`](https://jameshwade.github.io/measure/reference/measure_steps.html)
  lists
  [`step_sec_flow_marker()`](https://jameshwade.github.io/measure.sec/reference/step_sec_flow_marker.md)
  and
  [`step_sec_broad_standard()`](https://jameshwade.github.io/measure.sec/reference/step_sec_broad_standard.md),
  which were exported but not registered
  ([\#132](https://github.com/JamesHWade/measure.sec/issues/132)).

- [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
  warns when the averages depend on molecular weights outside the
  calibration standards. The warning gives the share of the area and of
  the Mz numerator that is extrapolated, for every `extrapolation`
  setting; `extrapolation = "linear"` used to say nothing. It also warns
  when no integration range is set and baseline noise contributes to the
  averages.

- [`step_sec_integration_window()`](https://jameshwade.github.io/measure.sec/reference/step_sec_integration_window.md)
  no longer mistakes baseline noise for polymer. It compares the local
  mean signal with the detector noise instead of testing single points
  against 1% of the maximum. In simulated traces with 0.5% noise and a
  dispersity of 2, the old window made Mz about 27 times too high. Each
  separated population is kept. Detection now runs on every sample, so a
  sample that elutes away from the training data is no longer cut off;
  use `scope = "training"` for one shared window. The step warns when
  signal reaches the end of the trace or when no signal is found.

- [`save_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/save_sec_calibration.md)
  no longer writes a `"gam"` calibration to YAML, which
  [`load_sec_calibration()`](https://jameshwade.github.io/measure.sec/reference/load_sec_calibration.md)
  could not read. Use `.rds`. Calibrations loaded from YAML also keep
  their residual error when the standards name their molecular weights
  `log_m`, `m`, `mol_weight` or `molecular_weight`. The uncertainty of
  the averages calculated from them was wrong
  ([\#145](https://github.com/JamesHWade/measure.sec/issues/145)).

- RI, UV and mass-normalized concentration curves now declare their
  quantity and unit for use in measure recipes. A smoothed concentration
  can feed a scattering calculation directly. A curve divided by its
  peak height is labeled as normalized and rejected as a concentration
  input ([\#60](https://github.com/JamesHWade/measure.sec/issues/60)).

- Raw UV/RI ratios and copolymer composition fits remember declared
  native detector units. A fit trained with UV in AU reports a unit
  change when given UV in mAU, before applying its response
  coefficients.

- Guides and the homepage now show detector processing, calibration and
  analysis results with labeled plots, captions and descriptive alt
  text. Examples distinguish simulated inputs, measured response
  diagnostics and calibration requirements; scattering guides describe
  the current single-angle calculations
  ([\#87](https://github.com/JamesHWade/measure.sec/issues/87)).

- The detector qualification guide now executes explicit
  time/volume-axis controls, delay direction and missing-gap checks, and
  a synthetic LALS calculation. Public installed-package qualification
  tools independently compare fixed observations with a Python oracle in
  CI, including copied tool and output paths containing spaces
  ([\#82](https://github.com/JamesHWade/measure.sec/issues/82)).

- [`step_sec_detector_delay()`](https://jameshwade.github.io/measure.sec/reference/step_sec_detector_delay.md)
  accepts explicit minute, second, mL, and uL axes. Positive delays move
  late target signals earlier with both correction methods, fixing the
  reversed interpolation direction. Index correction requires a uniform
  grid; interpolation preserves missing gaps and rejects unrepresentable
  results. Current reference/target grids must match
  ([\#82](https://github.com/JamesHWade/measure.sec/issues/82)).

- [`step_sec_concentration()`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md)
  accepts explicit minute, second, mL, and uL elution axes without
  changing coordinates. Mass normalization converts the sampled area to
  mL; invalid declarations and malformed curves fail before
  normalization. Named concentration units now convert consistently
  across detector calculations, fixing a factor-of-1,000 error
  ([\#82](https://github.com/JamesHWade/measure.sec/issues/82)).

- [`step_sec_exclude_regions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_exclude_regions.md)
  now keeps the regions from earlier steps. A second step used to
  replace them, which could put an excluded solvent peak back into the
  molecular weight averages.
  [`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md)
  now leaves out regions marked `"baseline"` or `"both"`; it used to
  ignore them, so results change for recipes that exclude regions before
  baseline correction. Sample-specific regions now stop with an error
  when the data has no `sample_id` column
  ([\#149](https://github.com/JamesHWade/measure.sec/issues/149)).

- [`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md)
  retains the current input column’s recorded concentration unit after
  correction, including unchanged-signal fallbacks. Untagged inputs stay
  untagged and invalid recorded units are rejected; no other cached
  column metadata is copied
  ([\#60](https://github.com/JamesHWade/measure.sec/issues/60)).

- [`step_sec_baseline()`](https://jameshwade.github.io/measure.sec/reference/step_sec_baseline.md)
  now tells you which edge lacks finite readings instead of erasing the
  rest of the trace. Linear, median, and spline fits use only finite
  readings within the selected edges. Short or entirely missing curves
  still return unchanged with a warning
  ([\#89](https://github.com/JamesHWade/measure.sec/issues/89)).

- The detector qualification guide now includes measured data. With
  detectors calibrated on BSA,
  [`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md)
  gave the molecular weights of four proteins from 29 to 479 kDa within
  2% of the values from their sequences
  ([\#60](https://github.com/JamesHWade/measure.sec/issues/60)).

- The new detector qualification guide uses fixed synthetic traces to
  check signed RI conversion, retained raw outputs, mg/mL versus g/mL
  mass balance, and the difference between negative-point counts and
  sampled-area shares. It documents minute-axis assumptions and physical
  qualification limits
  ([\#60](https://github.com/JamesHWade/measure.sec/issues/60)).

- `measure.sec` now requires R 4.5.0 or later
  ([\#70](https://github.com/JamesHWade/measure.sec/issues/70)).

- [`step_sec_mw_distribution()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_distribution.md)
  now respects row integration windows and exclusions, conserves mass
  within each retained interval, and keeps the CDF flat across excluded
  support. Differential curves encode discontinuities with repeated
  boundary locations and zero density across gaps; output grids include
  support boundaries when needed. A new guide demonstrates the full
  calibrated selection workflow
  ([\#57](https://github.com/JamesHWade/measure.sec/issues/57)).

- [`step_sec_mw_averages()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_averages.md)
  and
  [`step_sec_mw_fractions()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mw_fractions.md)
  now use each baked sample’s integration window and integration-purpose
  exclusions. An explicit `integration_range` overrides the stored
  window. Clipped boundaries are interpolated in the declared MW scale,
  and trapezoidal weights keep disconnected support separate without
  extrapolating calibration
  ([\#57](https://github.com/JamesHWade/measure.sec/issues/57)).

- [`step_sec_protein()`](https://jameshwade.github.io/measure.sec/reference/step_sec_protein.md),
  and
  [`step_sec_oligomer()`](https://jameshwade.github.io/measure.sec/reference/step_sec_oligomer.md)
  without a molecular weight column, now report dimer and trimer as `NA`
  when peaks elute before the monomer. They used to report 0% even when
  a dimer was present.
  [`step_sec_protein()`](https://jameshwade.github.io/measure.sec/reference/step_sec_protein.md)
  also warns
  ([\#150](https://github.com/JamesHWade/measure.sec/issues/150)).

- `hmws_threshold` in
  [`step_sec_aggregates()`](https://jameshwade.github.io/measure.sec/reference/step_sec_aggregates.md)
  and `aggregate_threshold` in
  [`step_sec_protein()`](https://jameshwade.github.io/measure.sec/reference/step_sec_protein.md)
  now take effect. Both were ignored, so percentages can change slightly
  at the default of 0.1%
  ([\#150](https://github.com/JamesHWade/measure.sec/issues/150)).

- [`step_sec_intrinsic_visc()`](https://jameshwade.github.io/measure.sec/reference/step_sec_intrinsic_visc.md)
  now converts recorded or explicit concentration units before
  calculating dL/g or mL/g. Composition uses calibrated two-channel
  responses to recover component mass fractions; UV/RI ratios
  distinguish raw detector responses from normalized concentrations.
  Inferred unit tags must persist when baking new data, and ratio
  smoothing preserves invalid points
  ([\#60](https://github.com/JamesHWade/measure.sec/issues/60)).

- [`step_sec_concentration()`](https://jameshwade.github.io/measure.sec/reference/step_sec_concentration.md)
  reports clipped detector values with a structured
  `measure_sec_negative_signal_clipped` warning. Its per-curve
  diagnostics include positive and negative sampled areas and the
  negative share of absolute sampled signal area, which can differ
  greatly from the percentage of negative points. Normalization rejects
  nonfinite or fully underflowed output and preserves ordinary numerical
  results ([\#60](https://github.com/JamesHWade/measure.sec/issues/60)).

- [`step_sec_lals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_lals.md),
  [`step_sec_rals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_rals.md),
  and
  [`step_sec_mals()`](https://jameshwade.github.io/measure.sec/reference/step_sec_mals.md)
  accept finite, nonzero signed dn/dc values because the scattering
  optical constant squares dn/dc. LALS/RALS also require explicit or
  recorded concentration units, convert mg/mL to g/mL before
  single-angle calculations, and reject misaligned detector curves
  ([\#60](https://github.com/JamesHWade/measure.sec/issues/60)).

- [`step_sec_universal_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_universal_cal.md)
  now uses `intrinsic_visc_col`. It used to ignore the measured
  viscosity and apply `K_sample` and `a_sample`, so results change for
  recipes that supply both; those two arguments are now optional with a
  measured viscosity. `calibration_col` and calibrations in
  log(\[eta\]M) (`log_eta_m`) now work; both used to stop with an error.
  New `viscosity_units` guards against mixing dL/g and mL/g
  ([\#151](https://github.com/JamesHWade/measure.sec/issues/151)).

- [`step_sec_ri()`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md)
  now respects `output_col`. A distinct output name preserves the raw
  source curve and its role; a named output requires one selected RI
  measure and cannot overwrite another column visible at that recipe
  stage. `NULL` keeps existing in-place processing, including multiple
  measures
  ([\#75](https://github.com/JamesHWade/measure.sec/issues/75)).

- [`step_sec_ri()`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md)
  accepts finite, nonzero signed scalar and sample-specific
  refractive-index increments. Its documentation now distinguishes the
  positive raw-to-RI conversion gain from the signed increment, matching
  the existing calibration arithmetic
  ([\#60](https://github.com/JamesHWade/measure.sec/issues/60)).

- [`step_sec_ri()`](https://jameshwade.github.io/measure.sec/reference/step_sec_ri.md)
  and
  [`step_sec_uv()`](https://jameshwade.github.io/measure.sec/reference/step_sec_uv.md)
  record the concentration units produced by detector normalization and
  allow mg/mL or g/mL output
  ([\#60](https://github.com/JamesHWade/measure.sec/issues/60)).
