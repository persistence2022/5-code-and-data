# Comparison with the earlier preload study

C. Xiong, *Fatigue Assessment and Optimization Design Methods for Ultra-High Upright Lattice Wind Turbine Towers*, PhD thesis, Sichuan University, Chengdu, 2025 (in Chinese), Sect. 3.4.3, pp. 107–108, Figs. 3.29–3.30.

The earlier study reported increases of 45.6% at TC1-18 and 47.2% at TC2-18 when preload fell from 100% to 50%. Applying the present calculation to the bending-moment cycles gives +0.6877% and −0.7285%. The difference at TC2-18 changes the sign of the comparison at all five reduced preloads. The historical calculation remains unresolved.

## Sources and denominator

The source workbook `荷载-热点应力全曲线-预紧力松弛.xlsx` is under `data/source_originals`. The totals in `变化曲线!A1:C7` are stored numbers. Columns B and C identify the two welds. The workbook provides no formulas for these totals. The script reads the six preload states in each column and calculates 100 × [D(β)/D(1) − 1] separately for each weld and each analysis. A common change of exposure units cancels in this ratio.

The current calculation reads the force and stress columns in `TC1-FX控制-预紧力` and `TC2-FX控制-预紧力`. Cell B5 in the first **stress** sheet averages B4 and B6. This entry corresponds to −2,400 kN or −403,920 kN m on the current axis, outside the loaded interval. The script evaluates that formula directly. It uses a 168.3 m arm, piecewise-linear interpolation, the prescribed stress correction and the two-branch FAT90 law. The 181,009 rows in `data/independent_MY_cycles.npy` already include history weights and cycle multiplicities. All twelve recomputed sums agree with the 11.5 m column of Table S8 to a relative tolerance of 1e−10.

The thesis describes 20-year mean–range matrices, fitted response functions and separate bending and torsion assessments (pp. 84, 90, 99–102). Its preload subsection does not specify the fitting coefficients, the exact matrix used or the role of torsion in Fig. 3.30. The current calculation uses simulated bending alone and reports damage per draw from a weighted mixture of histories. The comparison therefore uses relative changes. The stored totals alone cannot identify which modelling choice caused the discrepancy.

## Running the comparison

From the extracted Data and Code directory, use a fresh output path. The calculation was tested with Python 3.12.16, NumPy 2.5.5 and openpyxl 3.1.5.

```sh
python -B extensions/legacy_comparison/compare.py --root . --output legacy_run
```

[preload_comparison.csv](results/preload_comparison.csv) records the workbook cells, the two relative changes and their difference in percentage points (current minus earlier). The six decimal places allow computational comparisons. The earlier totals have only four decimal places.

## Optional check of the thesis plots

This step requires the local vector PDF of the cited thesis and PyMuPDF (tested with 2.2). The workbook comparison runs without the PDF. For the additional check, replace the example PDF path below.

```sh
python -B extensions/legacy_comparison/compare.py --root . --output legacy_plot_run --thesis "/path/to/thesis.pdf"
```

The reader is specific to PDF pages 119 and 120 of the cited edition. For each panel of Fig. 3.29 it fits an affine transformation from the six grid lines on each axis to their labels. It orders the six curves according to the legend and matches the 31 points in increasing force order. The maximum stress discrepancy across all 372 points is 0.0156 MPa. A least-squares fit through the origin of plotted moment against the corresponding tabulated force gives approximately 92.5 m for both panels. This value describes the **plotted axis**. It does not establish the arm used to compute historical damage. Equation (3-16) on p. 82 gives the hub-to-section height difference, which is 168.3 m for the geometry used here.

For Fig. 3.30, the reader calibrates the six preload and five damage grid lines independently. All twelve plotted damage values agree with the workbook when rounded to four decimal places. [plot_checks.csv](results/plot_checks.csv) contains aggregate discrepancies only. Neither step exports any thesis images or plot coordinates.

The [response sensitivity calculations](../input_sensitivity/sensitivity.py) vary the plotted arm, moment direction and fitted response on the **current** cycle population. These tests measure sensitivity to each choice. Establishing the historical computation would require the original weighted matrix, fitted functions, signs, load components and calculation procedure.

## Checking sign consistency within the simulations

```sh
python -B extensions/legacy_comparison/check_moment_shear.py --root . --output legacy_sign_run
```

The script reads the recorded moment and force channels at 0, 11.5 and 23 m. For each adjacent pair of stations it compares the moment difference A = My(lower) − My(upper) with the trapezoidal approximation B = 11.5 m × [Fx(lower) + Fx(upper)]/2. It pools all 2,976,342 time samples from 342 histories without occurrence weights. The reported errors are 100 × ‖A − B‖₂/‖A‖₂ and 100 × ‖A + B‖₂/‖A‖₂.

The [pooled errors](results/moment_shear.csv) are 0.139% and 0.087% for the recorded signs and approximately 200% after reversing one quantity. The tower histories therefore give consistent moment and shear directions within this check. Establishing the correspondence between the simulation axes and the separate finite-element model still requires a documented coordinate transformation.

