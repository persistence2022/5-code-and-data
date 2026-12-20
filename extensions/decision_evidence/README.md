# Load increments and ranking decisions

From the repository root, use Python with NumPy and openpyxl. Choose a new output directory.

```sh
python extensions/decision_evidence/summarize.py --output decision_evidence_results
```

The seven tables in `results/` use the original preload workbook and the response, grouping and probability data distributed with the study.

## Load and response

- `load_response.csv` gives signed stresses before stress correction. The workbook reader in `extensions/legacy_comparison/compare.py` evaluates the interpolated cell and returns the 31 force levels. The table uses the scalar convention My = (180.0 − 11.7) Fx, in kN m for Fx in kN.
- `signed_increments.csv` takes the stress at the upper force minus that at the lower force. The nominal and half-preload values come from the PRELOAD series. The additional MY series in `data/source_metadata.json` gives a second nominal reference. The signed changes in stress have the opposite orientation to the increasing stress maps used in the damage analysis.
- `attribution.csv` sums contributions for 200–400 and 400–600 kN from `figures/data/Fig09_interval_attribution.csv`. The subtotal and the net change over all intervals are percentages of nominal damage. The last column expresses the subtotal as a percentage of the signed net change.
- `cubic_derivatives.csv` fits a least-squares cubic to the negative of each raw stress series. The minimum derivative on the tabulated moment interval occurs at an endpoint or a zero of the second derivative. Units are MPa per kN m, before stress correction.

## Thresholds and calibration

- `threshold_counts.csv` pairs the two sharp constructions in `results/threshold_decisions/threshold_comparison.csv` by archive, weld, preload pair and threshold. A strictly positive lower bound or strictly negative upper bound resolves a comparison. The direct construction bounds the threshold contrast. The separate construction combines bounds on the damage difference and on the reference damage. Each distinct key identifies one weld, preload pair and threshold across the available archives. The suffixes `any` and `all` count keys resolved for at least one archive and for every available archive, respectively. The gain in percentage points uses the number of archive comparisons as the denominator.
- `calibration_regimes.csv` compares the scale radius with the lower and upper bounds on the first tie in `results/margin_screen/margin_screen.csv`. The maximum slope deviation is dimensionless and includes only cases above the upper bound.
- `loss_probabilities.csv` converts the fine-grid bounds in `results/order_probability/order_probability.csv` to percentages for half versus nominal preload. The independent columns use product measures. The supremum columns allow all couplings of the stated marginals. For grouped data, loss means that at least one admissible placement permits a tie or reversal at the sampled scales. The `decision` and `geometry` rows use response-informed and geometric groups, respectively. The `record` rows use the full record, with zero in the group-count field.

