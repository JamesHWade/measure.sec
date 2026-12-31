# Measured reference for light scattering molecular weights

This compares `measure.sec` with measured protein runs whose molecular weights
are known from their amino acid sequences.

## Declaration

This section was committed before `measure.sec` calculated any molecular weight
from these runs.

**Route.** Optilab refractive index and three-angle miniDAWN TREOS light
scattering, collected with ASTRA 7. Aqueous buffer, 25 °C, 659 nm, 0.5 mL/min.

**Data.** Five runs collected on 5 April 2019 with one set of detector settings,
from the Small Angle Scattering Biological Data Bank (SASBDB). SASBDB states that
its data are "free of all copyright restrictions and made fully and freely
available for both non-commercial and commercial use" and asks users to credit
the authors: Graewert et al., *Crystals* 10(11):975 (2020). `runs.csv` lists the
entries.

**Reference values.** The molecular weight SASBDB lists for each protein, which
follows from its sequence and number of subunits. No light scattering result goes
into it.

**Calibration.** The BSA monomer run sets the detector constants, delays and peak
broadening, through `measure_sec_detector_calibration()`. The BSA result is
therefore not evidence. The other four runs are the test. Calibrating this way
avoids ASTRA's conversion from volts to Rayleigh ratio, which the files do not
document.

**Calculation.** Fixed for all runs:

1. Keep 10 to 35 minutes. That starts after the void time and ends before the
   salt peak. Put the refractive index on the light scattering time points by
   linear interpolation, and use volume in mL as the axis.
2. Subtract a baseline through the medians of the first and last 10% of points.
   Medians, because dust makes one-sided spikes at 49 degrees.
3. Calibrate on the BSA monomer between 26.5 and 30.5 minutes.
4. For each test run, correct delay and broadening, convert refractive index to
   concentration with the authors' dn/dc, and apply `step_sec_mals()` with the
   Zimm formalism at 49, 90 and 131 degrees.
5. Take the weight-average molecular weight over the authors' own peak limits.
   They are given on the light scattering axis, so they are moved to the
   refractive index axis by the delay recorded in each file.

**Tolerance.** Each of the four test proteins must be within 5% of its reference
value. Folta-Stogniew and Williams (*J Biomol Tech* 10:51–63, 1999, PMC2291588)
measured 14 protein standards from 12 to 475 kDa by the same route and reported
an accuracy of ±5%.

**What was already known.** This was not a blind test. While looking for data,
ASTRA's stored results had been seen to lie 2.4% to 5.5% below the reference
values. Calibrating on BSA removes the part of that which all runs share. The
tolerance comes from the 1999 study and was not adjusted to these runs.

**If a run misses the tolerance**, it is reported as a miss, and neither the
calculation nor the tolerance is changed to rescue it.

## Result

First run of `compare.R`, on 31 December 2026, with nothing changed since.

| Protein | SASBDB entry | Reference (g/mol) | `measure.sec` Mw (g/mol) | Difference |
|---|---|---|---|---|
| Carbonic anhydrase | [SASDFP8](https://www.sasbdb.org/data/SASDFP8/) | 29,113 | 29,606 | +1.7% |
| BSA dimer | [SASDFR8](https://www.sasbdb.org/data/SASDFR8/) | 132,864 | 132,820 | −0.03% |
| Alcohol dehydrogenase | [SASDFS8](https://www.sasbdb.org/data/SASDFS8/) | 147,396 | 146,420 | −0.7% |
| Apoferritin | [SASDFN8](https://www.sasbdb.org/data/SASDFN8/) | 479,448 | 486,122 | +1.4% |
| BSA monomer (calibration) | [SASDFQ8](https://www.sasbdb.org/data/SASDFQ8/) | 66,432 | 66,490 | +0.1% |

All four test proteins are within the declared 5%. The package gave no warnings
for any run.

A separate calculation without `measure.sec`, from the ratio of whole-peak areas
at each angle, gave differences between −1.4% and +3.7%.

## What this covers

- One instrument, one day, one aqueous buffer, and proteins from 29 to 479 kDa.
- `measure_sec_detector_calibration()`, detector delay and broadening,
  `step_sec_ri()`, `step_sec_mals()` and `step_sec_mw_averages()`.
- Molecular weight relative to a protein of known mass.

It does not cover:

- a detector constant taken from toluene or from ASTRA
- the angular fit for large molecules: these proteins are too small for the three
  angles to differ much
- radius of gyration, viscosity, broad polymers, organic solvents or 90/7 degree
  detectors
- other instruments or laboratories

## Run it again

```sh
Rscript tools/mals-reference/compare.R results.csv
```

The script stops with an error if a test protein is outside the tolerance. CI
runs it on every pull request.

`data/` holds the detector signals between 10 and 35 minutes, before any
correction. They were extracted from these files, which are in the full archive
of each entry:

| File | SHA-256 |
|---|---|
| `BSA_monomer_SASBDB_S200_Increase_HEPES.afe7` | `0535c3eaa323c72ca7945a88ff825d5ea8882ab2548f1f96a7a4fc4501573a04` |
| `Carbonic_anhydrase_SASBDB_S75_Increase_HEPES.afe7` | `02f6e1b09ab6534dbae4eb884b31385eec8a65153882c6c539768f38111b2df2` |
| `BSA_dimers_SASBDB_S200_Increase_HEPES_2.afe7` | `0b20d9c45f92a8a0476908b9fc5170af8544b2960c9312eafe2cd9b7a5f4260f` |
| `Alcohol_dehydrogenase_SASBDB_S200_Increase_HEPES.afe7` | `fac109b31ee508b4c01b31a95bbed25a89f24f1c91e0ba8f2e9f8292a2b46c28` |
| `Apoferritin_SASBDB_S200_Increase_HEPES_2.afe7` | `e5c8088f325cb8f0ef4e67ae6f9632191e87435b0056a37a5261642e0a1bab62` |

`extract.py` reads one of them with the Python standard library. Its output was
cut to 10 to 35 minutes and compressed. The original files hold account names,
so they are not kept here.

```sh
python3 tools/mals-reference/extract.py BSA_monomer_SASBDB_S200_Increase_HEPES.afe7 bsa_monomer.csv
```
