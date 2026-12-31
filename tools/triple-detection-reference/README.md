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

## Result

Run on 31 December 2026. Every comparison with a limit is inside it, and nothing
in the calculation changed afterward.

**A and B. Dextran, calibrated on the pullulan of the same night**

| Session | Mw (g/mol) | Against OMNISEC | Against nominal | Intrinsic viscosity (dL/g) | Against OMNISEC |
|---|---|---|---|---|---|
| 12 Sep 2017 | 71,249 | +0.5% | +4.8% | 0.263 | −1.2% |
| 21 Feb 2018 | 66,233 | +0.6% | −2.6% | 0.267 | +0.7% |
| 20 Mar 2018 | 67,263 | +1.9% | −1.1% | 0.257 | −1.6% |
| 27 Mar 2018 | 66,757 | −0.1% | −1.8% | 0.260 | −0.7% |

**C. The 2017 pullulan with constants from February 2018**

73,100 g/mol against the assigned 72,812, a difference of +0.4%.

**Reported without a limit**

| Session | Mn against OMNISEC | Dispersity against OMNISEC | Recovered mass | OMNISEC |
|---|---|---|---|---|
| 12 Sep 2017 | +3.6% | −3.0% | 93.0% | 92.7% |
| 21 Feb 2018 | +7.1% | −6.0% | 66.3% | 66.7% |
| 20 Mar 2018 | +7.5% | −5.2% | 88.4% | 88.5% |
| 27 Mar 2018 | +6.2% | −5.9% | 107.7% | 107.6% |

Across the four sessions Mw varies by 3.4% and intrinsic viscosity by 1.7%
(coefficients of variation). OMNISEC's own results vary by 3.5% and 1.0%.

What to make of it:

- Mw and intrinsic viscosity depend on whole-peak areas, and they agree well. Mn
  and dispersity depend on the ends of the peak and on how each program treats
  broadening. There the package gives a narrower distribution than OMNISEC, for
  a reason not yet examined.
- Only two thirds of the dextran was recovered on 21 February 2018. OMNISEC finds
  the same, so the loss is in the injection or the recorded concentration. Mw
  does not depend on it, because light scattering and refractive index lose the
  same share.
- The package warned once per run that negative concentration readings were
  clipped to zero. They lie at the edges of the window.
- Peak areas taken without `measure.sec`, with the same baseline and windows, give
  Mw within 1% and intrinsic viscosity within 1% of the package.
- Taking 0.4 or 0.6 for the column slope, or 670 nm for the laser, changes Mw and
  intrinsic viscosity by less than 0.05%.

The first three sessions were calculated before OMNISEC's results were read. The
fourth was still downloading at that point, so its OMNISEC result was seen first.

## What this covers

- One laboratory and one OMNISEC system over six months, two column sets, one
  aqueous buffer, and polysaccharides from 53,000 to 73,000 g/mol.
- `step_sec_viscometer()`, `measure_sec_detector_calibration()`, detector delay
  and broadening, `step_sec_ri()`, `step_sec_triple_detection()` at 90 degrees,
  and `step_sec_mw_averages()`.

It does not cover:

- a test polymer with a certificate at hand
- the low angle, or large molecules: the size correction is at most 5% in any
  slice of these samples
- organic solvents, or highly branched and very broad polymers
- exports from OMNISEC v11 or later, or triple detection exports from ASTRA

## Run it again

```sh
Rscript tools/triple-detection-reference/compare.R results.csv
```

The script stops with an error if a comparison is outside its limit. CI runs it on
every pull request.

`data/` holds OMNISEC's filtered signals from 12.0 to 20.1 mL, before any
correction. `extract.py` reads them from the archives with the Python standard
library:

| Archive | Session | SHA-256 |
|---|---|---|
| `Table 6 - pectin source data.OmnisecArchiveV20` | 12 Sep 2017 | `0162937f359ec9a3898deca33c8c9def0b78957e4af38fe3331aee333c8e5f10` |
| `Table 6 - fibersol-2 source data.OmnisecArchiveV20` | 21 Feb 2018 | `219b530e8db70f3be50771355edbf4a4d145cbb40757d6fde35cae79aebb3854` |
| `Table 4 - source data 1.OmnisecArchiveV20` | 20 Mar 2018 | `212a9e12b9eb186e2d1fe92b1228987001ebe5cb5414a1cbbaeb3063852a1bbc` |
| `Table 7 - source data 1.OmnisecArchiveV20` | 27 Mar 2018 | `b08cbf349d405954ebb5a12573eb7a9cefd32c5d2cc36968dffbc5aa1fa539fe` |

The format is not documented. The reader was checked against the spreadsheet the
authors published for the Fibersol-2 run. Refractive index and both light
scattering signals match to the last printed digit. Differential pressure
differs by up to 0.24, on a peak of about 40 for the standards.

`omnisec.csv` holds results stored in `ChromeData.xml` in each archive, under
number codes: 1 is Mn, 2 Mw, 5 intrinsic viscosity, 10 dispersity and 15
recovered mass. Codes 2 and 10 return the paper's values for pectin and
Fibersol-2 (table 6), and code 5 returns the assigned value of each pullulan.
Codes 1 and 15 are inferred: Mw divided by code 1 is the dispersity, and code 15
follows from the refractive index areas and injected masses.
