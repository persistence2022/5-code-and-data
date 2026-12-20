# Independent slope-allocation check

This calculation reconstructs the twelve original hotspot–preload comparisons and their 360 load-interval contributions from the 181,009 weighted cycle rows and response knots. It uses segment-overlap stress ranges, a separately implemented fatigue law and knee-split three-node Gauss–Legendre integration of the fatigue-law derivative. It does not read production secants or sensitivities. The production damage and interval records are read only for comparison.

Requirements: Python 3.12 and NumPy 2.3.5. The recorded execution used Python 3.12.14, NumPy 2.3.5 and 64-bit Windows. No MATLAB runtime is required for this independent check.

From the package root, run:

```text
python extensions/independent_slope_gauss/verify_gauss_allocation.py --root . --output results/independent_slope_gauss_new
```

The output directory must not already exist. Inputs are read without alteration and their SHA256 checksums are verified again at completion. A fresh output directory is required on each run.

Six analytic secant examples are checked before the full calculation. They cover both power branches, a crossing of the fatigue knee, an equal-range case and small nonzero ranges. Their relative tolerance is 1e-12. Three-node Gauss integration is exact in real arithmetic for the degree-at-most-four derivative within each branch.

Each comparison uses the independently computed sum of the two damages as its normalization. `gauss_states.csv` reports both reconstruction against the weighted sum of pointwise damage differences and reconstruction against the difference of separately summed damages. These are algebraically equal and can differ in floating-point arithmetic. `gauss_intervals.csv` compares every independently reconstructed interval contribution with the production contribution. All these normalized discrepancies use the 1e-10 acceptance criterion specified in the manuscript. Zero nominal-state controls remain included.

The supplied `results/independent_slope_gauss` contains all twelve state rows, all 360 interval rows, the execution environment, input checksums and the script checksum. These checks concern the numerical realization of the stated range-only response model and its allocation identity.
