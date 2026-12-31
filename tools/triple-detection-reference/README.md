# Measured reference for triple detection

This compares `measure.sec` with dextran runs from a real triple-detector
system. Each run was calibrated with a pullulan standard injected the same
night.

## Declaration

This section was committed before `measure.sec` calculated any result from these
runs, and before OMNISEC's own results in the same files were read.

**Route.** Malvern OMNISEC RESOLVE and REVEAL: refractive index, right-angle
light scattering and four-capillary viscometer. Two columns, phosphate-buffered
saline with 0.02% sodium azide, 20 °C, 0.75 mL/min.

**Data.** Four sessions between September 2017 and March 2018, each with one
pullulan and one dextran injection. They come from Preska Steinberg et al.,
*eLife* 8:e40387 (2019), source data for tables 4, 6 and 7, published under CC0
([doi:10.5061/dryad.kd1qt0p](https://doi.org/10.5061/dryad.kd1qt0p), copy at
[Zenodo record 5049350](https://zenodo.org/records/5049350)). `runs.csv` lists
the injections with the concentrations, volumes and dn/dc recorded in the files.

**Calibration.** Each session's pullulan sets that session's constants, delays
and peak broadening through `measure_sec_detector_calibration()`. Its molecular
weight, dispersity and intrinsic viscosity are the values the laboratory entered
in OMNISEC. They look like certificate values, but the certificate is not in the
files.

**Calculation.** Fixed for all runs:

1. Keep 12.0 to 20.1 mL. That ends before the salt peaks. Divide the
   differential pressure by 1,000. The files give no units, but the sizes of the
   two signals fit Pa for differential and kPa for inlet pressure.
2. Subtract a baseline through the medians of 12.0–14.0 mL and 19.9–20.1 mL from
   refractive index, light scattering and differential pressure.
3. Calculate specific viscosity from both pressures.
4. Calibrate on the pullulan between 16.0 and 19.9 mL, at 90 degrees and 640 nm,
   with a refractive index of 1.333 for the solvent. The column slope is taken as
   0.5 decades of molecular weight per mL. It only separates the shift caused by
   dispersity from the delay.
5. For the dextran, correct delay and broadening, convert refractive index to
   concentration with a dn/dc of 0.148 mL/g, and apply
   `step_sec_triple_detection()` with its defaults.
6. Take averages between 14.5 and 19.9 mL.

**Reference values and tolerances.**

| Comparison | Limit |
|---|---|
| A. Dextran Mw and intrinsic viscosity against OMNISEC's stored results for the same injection, in each session | 5% |
| B. Dextran Mw against its nominal 68,000 g/mol, in each session | 10% |
| C. Mw of the 2017 pullulan (assigned 72,812 g/mol) with the constants of the February 2018 session | 10% |

Malvern's [guide to standards](https://www.malvernpanalytical.com/en/learn/knowledge-center/technical-notes/tn140516viscotekstandards)
calls an instrument correctly calibrated when molecular weight and intrinsic
viscosity are within 10% of the certified values. That is the limit for B and C.
In A the signals and the standard are the same, so only the calculation differs.
It may use up half of the 10%.

Mn, dispersity, recovered mass and the spread between sessions are reported
without a limit.

**Limits known in advance.**

- The files name the dextran only "Dextran 68k". Its certificate values are
  missing, so B is a check against a nominal value.
- C is not a same-day calibration, and the two sessions used different columns.
  Intrinsic viscosity is left out of C, because the 2017 inlet pressure is a
  constant 104 kPa instead of a live reading near 53. The viscometer constants of
  the two sessions are therefore not comparable.
- The low-angle detector is not used. It reads a constant 2,500 mV in 2017, and
  the authors left it out of their own results because of noise.
- In the February 2018 pullulan run, a pump disturbance crosses the top of the
  viscometer peak. The run is kept.

**What was already known.** OMNISEC's calibration constants and integration
limits had been seen in the files. No calculated molecular weight, intrinsic
viscosity or recovered mass of the standards had been.

**If a comparison misses its limit**, it is reported as a miss, and neither the
calculation nor the limit is changed to rescue it.
