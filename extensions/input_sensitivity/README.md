# Conditional sensitivity, stress-domain rainflow and probability onset

The three calculations use the supplied load histories, stress maps, weight registers, cycle records and published numerical tables. Each response is static, monotone and memoryless. The results describe the specified input scenarios. They do not estimate field failure rates, calibration errors or lifetimes.

## Reproduction

Run the following commands from the root of Data and Code in a working copy. Use the environment in `requirements_probability.txt`. These additional checks were run under Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1 on Windows. Keep Python assertions enabled. Use a fresh output directory. The three commands write different CSV files and refuse to replace existing files.

```text
python -B extensions/input_sensitivity/rainflow_check.py --root . --output results/input_checks_new
python -B extensions/input_sensitivity/sensitivity.py --root . --output results/input_checks_new
python -B extensions/input_sensitivity/onset_check.py --root . --output results/input_checks_new
```

Reference CSV files are under `extensions/input_sensitivity/results`. Compare the row keys, counts and numerical values. Floating-point summation order and solver versions can affect trailing digits. The occurrence-weight columns, source paths, cycle table, hotspot ordinates and dimensions follow the main data dictionary. The 11.5 m input uses `height_sensitivity/inputs/cycles115.bin`, checked against `data/original_cycles.bin`. Each cycle contributes its half or full multiplicity multiplied by the normalized weight of its history. All calculations use a continuous two-branch FAT90 law without a cutoff.

## Counting cycles before and after mapping the stress

`rainflow_check.py` reads the ninth column of each source history, converts My from N m to kN m and counts each history separately. It then evaluates the signed stress at every sample for each of the twelve preload maps, applies the stress factor once and repeats counting in the stress domain.

The independent stack implementation removes plateaus, retains the end values and reversals, and compares the two most recent ranges. If the newer range is at least as large as the preceding range, the preceding pair is counted as a full cycle and removed. A pair beginning at the bottom of the stack contributes half a cycle and only its initial point is removed. Each consecutive pair left at the end contributes half a cycle.

Within each history, the comparison sorts by multiplicity, lower endpoint rounded to seven decimal places to stabilize tied sort keys, and upper endpoint. It checks both endpoints **before rounding** and requires identical row counts and multiplicities. For a decreasing stress response the higher moment gives the lower stress. Checks on the delivered records require absolute endpoint differences at most 1e-7 kN m and 1e-9 MPa and relative damage discrepancy at most 1e-10 per history.

* `rainflow_histories.csv` contains one row per history and response. Direct and mapped damage include multiplicities. The normalized history weight is stored separately.
* `rainflow_summary.csv` gives the weighted sums and relative discrepancies for each response. Row and half-cycle counts refer to the same 342 histories for every response.

These checks concern open histories and the specified scalar maps. They leave block concatenation, hysteresis and multiaxial stress modelling outside the comparison.

## Response and loading scenarios

`sensitivity.py` writes four tables. Each relative change equals 100 times the ratio of damage at the lower preload to damage at the higher preload minus 100.

* `response_checks.csv` gives all 30 within-weld pairs under twelve scenarios. Table S16 uses `PCHIP` for direct evaluation of the shape-preserving piecewise cubic Hermite interpolant at the original cycle endpoints. The [interpolation and increment tables](../ranking_decisions/README.md) also give the direct comparison from the weighted cycle file and the errors in local stress increments. The last field lists thresholds in percent whose strict sign changes from the PWL31 Mean calculation. Empty fields indicate no change. PWL61 keeps the 31 original ordinates, adds the shape-preserving cubic Hermite interpolant at each of the 30 midpoints and joins all 61 points by straight lines. The added values are synthetic. Two omission checks remove the indicated moment node from every map. The full-cycle-only check suppresses residual half-cycle contributions to measure their influence. The 11.7 m check reads the supplied alternative counts after time-domain interpolation. The 92.5 m axis substitution, reflected moment axis and global least-squares cubic are diagnostic changes only. They neither establish an earlier calculation procedure nor replace the 168.3 m transformation. The cubic has no associated piecewise-linear enclosure here.
* `ordinate_checks.csv` shifts one raw signed half-preload ordinate before stress correction, holding nominal preload fixed. At each of five nonnegative moments the table reports changes at ±0.12 MPa. A sign-changing interval from zero to +1 or −1 MPa is refined with Brent's method to a displacement tolerance of 1e-12 MPa. The first bracketed tie is reported. An empty field means neither endpoint test bracketed a tie. This does not exclude a tangency. The perturbation sizes describe sensitivity and carry no assumed error distribution.
* `paired_counts.csv` checks 4,368 original numerical intervals in `results/threshold_decisions/threshold_comparison.csv` against direct targets. It then aggregates the two sharp formulations over the 546 archive-specific queries by weld, preload pair and threshold. Each of the 90 rows gives the number of available designs, the number resolving the question under each formulation and the difference. Six designs apply to each question, with a seventh for half versus nominal preload. A count of at least one denotes success on some available design. This summary does not select a universal design.
* `weight_checks.csv` reports the two half-preload comparisons under three fixed assignments. Mean, Text and Sheet use `weight_total`, `weight_original` and `weight_xlsx_original` respectively in `case_weight_alignment.csv`. Each column is normalized to its own sum. Both responses share the same weights. Percentages for residual half cycles and DLC 1.2 use nominal damage under the indicated assignment as denominator.

## Probabilities and local scaling

`full_record.py` sums the cubic and fifth powers separately between stress-range knee crossings and stores cumulative sums for cycles that can cross. It checks the scaled curves against direct sums at 0.99, 1 and 1.01. Bisection uses 47 steps for the first opposing-corner tie and the inverse scaled damage. The horizontal coordinate x is the relative position in the scale interval of the higher-damage response. The vertical coordinate v is one minus the relative position of the lower-damage response. Both coordinates lie between zero and one. Only the active horizontal interval from zero to the intercept at v = 0 is subdivided. For the cases tested, both active tail coordinates stay below one-half.

The independent estimate averages left and right rank-weighted rectangles. Its grid allowance is half their difference. The grid estimate of the maximum over couplings minimizes the sum of the two marginal tail ranks. It can exceed the continuous minimum by at most the largest horizontal rank step, since rounding a minimizing cut to the right cannot increase its vertical tail rank. These are discretization allowances in real arithmetic. They exclude roundoff and model uncertainty.

* In `weight_checks.csv` the two marginal scales are uniform within 0.1% of unity. The first tie is expressed as a percentage half-width. The probability estimates are percentages and numerical changes and allowances are in percentage points. The active grid has 65,536 intervals and the comparison grid has 16,384. Mean estimates are checked against the distributed full-record brackets in `results/order_probability/order_probability.csv`.
* `onset_check.py` uses the primary assignment and all 30 full-record pairs. For each normalized excess λ = 1/8, 1/16, …, 1/256, the amplitude is the recomputed first tie divided by (1 − λ). The independent and maximum probabilities are evaluated on 16,384 active intervals under uniform and symmetric triangular marginals. The comparison uses 8,192 intervals. The leading coefficients are taken from `results/coupling_limits/onset_coefficients.csv`. They enter only the comparison with the finite-amplitude values.
* `onset_convergence.csv` contains 720 comparisons. Both probabilities and amplitudes here are fractions. Relative error is the absolute difference between the grid estimate and the leading term divided by the leading term. The normalized grid change uses the absolute difference of the two grid estimates with the same denominator. The grid allowance is in probability units. `onset_summary.csv` reports maxima and medians over 30 pairs. The comparisons quantify finite-amplitude agreement and grid sensitivity. They do not establish monotone convergence or certified numerical errors.

