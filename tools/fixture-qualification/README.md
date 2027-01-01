# What the SEC fixtures measure

From the repository root, run:

```sh
Rscript tools/fixture-qualification/standards.R . /tmp/sec-fixtures
```

The script replays the twelve polystyrene standards and compares all 129,612
rows with the distributed data. It captures the signal before drift, after drift,
and after noise. It also measures the maximum on each recorded trace before and
after the same linear edge subtraction used in the calibration tutorial.

It stops unless the standards elute in order at every stage, each corrected peak
is within 0.01 minutes of the time its molecular weight gives, and the fitted
cubic falls over its whole range.

`standards-qualification.pdf` compares the peak times.
`standards-stage-summary.csv` gives the twelve individual results and
`standards-fit-summary.csv` the fit at each stage. The peak time is the center of
the part above half the height. The highest single reading moves by up to a few
hundredths of a minute with the noise.

The replay evaluates generator definitions without running the commands that
write package data. Outputs go to the directory supplied on the command line.

## Compare the unknowns with their assigned values

Install the checkout, then run
`Rscript tools/fixture-qualification/unknowns.R . /tmp/sec-fixtures`.
The script compares the installed data with the source files, calibrates on the
raw standards and runs the public recipe on each unknown. It then repeats the
integration without package code, and compares both implementations with a
two-component mixture whose mass fractions give known Mn, Mw, and Mz.

It stops unless Mn and Mw are within 3% of the assigned values for every sample
that elutes between the first and last standard. `Unknown-HMW` does not, so its
averages are reported but not checked. In `unknown-moment-qualification.csv`,
`calibrated_area_fraction` is the part of each peak between the standards.

## Check the direction of a detector delay

`Rscript tools/fixture-qualification/delays.R . /tmp/sec-fixtures` replays
the distributed detector fixtures. In `sec_triple_detect` and
`sec_raw_multidetector`, a positive delay places the target later: move the
original sample times forward by the delay in minutes, then correct by sampling
the target at time plus delay. The generators repeat the endpoint signal outside the original grid; the
runtime correction returns missing values outside the target grid.

The script runs the raw generator again at 0.5 mL/min to detect a missing
volume-to-time conversion. Twelve clean, broad and noisy controls check both
signs and both axis units against direct sample indexing, including the missing
boundaries. The noisy cases translate one fixed realization; they are not
estimates of physical detector lag from two independently noisy signals.
