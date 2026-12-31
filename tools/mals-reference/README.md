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
