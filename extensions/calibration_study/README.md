# Calibration constraints, signed moments and dependence

From the root of Data and Code, use the environment in `requirements_probability.txt` (Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1). Keep assertions enabled. Choose a new output directory.

```text
python -B extensions/calibration_study/calibration.py --out results/calibration_new
```

The six reference tables are in `extensions/calibration_study/results`. The program reads `original_cycles.bin` and `source_metadata.json` in `data`. A different input folder can be supplied with `--data`. Calculations use the 181,009 weighted 11.5 m cycle records, primary history weights, the 168.3 m lever arm and signed piecewise linear stress curves. The common correction multiplies the stress ranges once. Dividing the corrected range by the FAT90 knee gives r. Each record contributes its weight times 10⁻⁷ min(r³, r⁵). Relative change equals 100 times the damage ratio of half to nominal preload minus 100. Floating-point summation can affect the last digits.

## Stress calibration at unit scales

* `constrained_radii.csv` brackets the smallest error radius permitting equal damage. The radius bounds each signed ordinate error in MPa before correction. The three modes allow all ordinates to move (`free`), preserve consecutive differences at the listed force nodes (`increments`), or hold the listed ordinates fixed (`exact`). In the second mode the listed nodes share one unknown offset per response. All other errors may vary separately. Both states use the same set of constraints and can have different errors.
* `safe_MPa` is a sufficient radius for strict ordering. The interpolation differences are combined for each shared offset before taking absolute row sums. Multiplying these sums by the radius bounds the possible range errors. The higher baseline damage uses reduced ranges clipped at zero, and the lower baseline damage uses increased ranges.
* `witness_MPa` gives a feasible reversal, hence an upper bound on the radius permitting a tie. Each free error follows the sign of the corresponding baseline damage derivative for the lower state and its opposite for the higher state. The program bisects each contrast on [0, 2] MPa 32 times, subtracts 10⁻⁹ MPa from the lower endpoint of the sufficient test and adds 10⁻⁹ MPa to the upper endpoint of the feasible test. It then interpolates both perturbed maps directly to check monotonicity and reversal.
* `single_node.csv` gives opposite signed changes at 800 kN. All other ordinates remain fixed. These are deterministic stress perturbations, with no estimated probability of occurrence.

## Signed inputs

* `direction.csv` compares the recorded moment (sign +1) with its reflection (sign −1). For a recorded moment of +100,980 kN m the columns for 600 kN give the raw stresses at +600 and −600 kN, respectively. The first tie is the percentage half-width at which opposing scales first allow equal damage. Brent's method solves the opposing-corner contrast on [0, 0.1] in fractional units with absolute tolerance 10⁻¹⁵.
* `direction_decisions.csv` gives signs of damage A minus (1 + threshold_pct/100) times damage B at unit scales. Each weld has 15 preload pairs at three thresholds. A change of sign sets `changed` to one.
* `negative_endpoints.csv` counts records with both raw interpolated stresses strictly below zero using the recorded direction. The damage percentage is their weighted share at each weld and preload.

## Equal Pearson correlations

`equal_correlation.csv` uses TC2-18 and uniform multipliers on [0.999, 1.001]. For a uniform nominal rank U, the half-preload rank is (U + shift) modulo one. The Pearson correlation is 1 − 6a(1 − a), where a is the absolute shift. The event is nominal damage less than or equal to half-preload damage. Each of 10,000 equal rank intervals maps to a single interval up to endpoints of zero probability. Monotonicity bounds the contrast by evaluating opposite endpoints in each pair. The program requires both bounds to have the same strict sign. The loss percentage counts intervals with negative upper bound. The final column is the smallest absolute bound divided by nominal damage at unit scale.

