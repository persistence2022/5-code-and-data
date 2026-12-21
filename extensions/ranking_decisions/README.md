# Fatigue rankings under separate stress scales

## Reproduction

Use Python 3.12 with the packages in [requirements_probability.txt](../../requirements_probability.txt). Run the following command from the package root or give the full path to the script. Input files are located relative to the script. Choose a fresh output directory.

```text
python -B extensions/ranking_decisions/calculate.py --output results/ranking_new
```

The Python calculation uses the response maps and the edge routine in [check_order_probabilities.py](../../scripts/check_order_probabilities.py). For each archive it partitions the edges at response knots and evaluates endpoints, fatigue knees and stationary points. It obtains an upper endpoint by interchanging the two states and negating the minimum. Each endpoint includes the allowance defined in Section 3.3.

For a second calculation, call the MATLAB polygon search from the package root. The MATLAB function uses the same archive cells and scales. It computes both endpoints together with `sharp_box_bounds` and obtains the allowance from `interval_bounds`.

```matlab
addpath(fullfile(pwd,'extensions','ranking_decisions'))
corner_extrema(fullfile(pwd,'results','corners_new'))
```

Supply that CSV to the Python calculation to compare both endpoints at all five scale pairs for every archive. Choose an unused output path.

```text
python -B extensions/ranking_decisions/calculate.py --matlab results/corners_new/corner_extrema.csv --output results/ranking_comparison
```

The comparison requires matching signs and a maximum absolute difference of at most 1e−10 after division by the sum of both full-record damages at unit scales. The scripts use the [preload archives](../../results/preload_analysis/), the two threshold tables in `results/threshold_decisions` and `results/weight_linked`, and the scientific inputs identified below. The [reference tables](results/) use the Python calculation. Compare numerical columns with allowance for floating-point summation and compare the keys, signs and counts exactly.

## Decisions from grouped cycles

- `corner_extrema.csv` gives 910 pairs of lower and upper endpoints for the 182 archive comparisons. Join `case_id` to [query_results.csv](../../results/preload_analysis/query_results.csv). A is the smaller preload and B the larger. With signed radius t, A has scale 1 − t and B has scale 1 + t. The contrast is damage at A minus damage at B. Both bounds in one row refer to this same scale pair. The allowance `padding` is subtracted from the minimum and added to the maximum. All three fields are in dimensionless damage units.
- `classification.csv` gives one row per archive and positive half-width e. A positive `unit_sign` means A has strictly greater damage at unit scales for all placements, a negative sign means B does, and zero means neither order is guaranteed. Write L(t) and U(t) for the endpoints at t. The class is `strict` if L(e) > 0 or U(−e) < 0. It is `universal_tie` if U(e) ≤ 0 and L(−e) ≥ 0. Every fixed compatible placement then admits equal damage at some scale pair, which may differ by placement. The remaining class, `mixed`, contains both placements admitting a tie and placements preserving a strict order. Separate scales vary over a deterministic square.
- `class_counts.csv` counts the three classes for all 182 comparisons and the subset resolved at unit scales. The `pairs_any` field counts distinct weld and preload pairs represented in a class at least once. A pair can occur in several classes across different archives. The last two fields count members of the class that also pass the respective two-threshold test.
- `paired_thresholds.csv` uses sharp bounds, a positive denominator and unit scales. Passing both tests means that the lower endpoint at −0.5% is positive and the upper endpoint at +0.5% is negative. The same archive must pass both. The two methods optimize the threshold contrast directly or combine the difference and reference intervals. The fields `pass_and_rank` and `pairs_pass_and_rank_any` also require that the same archive resolve the zero threshold. Fields ending in `_any` count distinct weld and preload pairs for which at least one archive meets the criteria. The four assignment rules are defined in [the data dictionary](../../data_dictionary.md). The average assignment gives the primary results in `classification.csv`.
- Passing both thresholds places the unit-scale damage ratio in (0.995, 1.005). The fatigue law has logarithmic slope at least three on both branches. Thus the opposing corners change the ratio by at least the factor `ratio_factor` = [(1 + e)/(1 − e)]³ in the respective directions. For e = 0.001 this factor exceeds both 1.005 and 1/0.995. The two-threshold test then suffices for the universal tie condition. For e = 0.0005 it does not suffice.
- `record_counts.csv` uses all 181,009 rows of [the weighted cycle record](../../data/original_cycles.bin) with the primary weights. It counts full-record decisions for each threshold and scale half-width over 30 pairs. The endpoint calculations use opposite corners for the minimum and maximum. The comparison with [weight_bounds.csv](../../results/weight_assignment/weight_bounds.csv) uses the primary columns.

## TC2-18 at half and nominal preload

These tables use the primary weights and 128 or 2,048 response-informed cells. The orientation is nominal minus half because nominal damage is higher at unit scales on the full record. A percentage contrast divides this signed difference by the full-record nominal damage at unit scales and multiplies by 100.

- `corner_bounds.csv` gives the interval at the adverse scale pair for this orientation. The nominal scale is 1 − e and the half-preload scale is 1 + e. Raw endpoints exclude the empirical allowance, and the last two fields include it. The denominator `reference` is used only to display the contrasts.
- `fixed_contrasts.csv` concentrates the mass of each cell at the unit-scale endpoint pair in `info.argmin` for placement A or `info.argmax` for placement B in the corresponding `case_decision_*_h2_b50_100.mat` archive. The source arrays minimize and maximize half minus nominal, respectively. Consequently placement A maximizes the nominal-minus-half contrast at unity. The positions stay fixed while the scales vary. Both placements are labelled measures on the prescribed supports.
- `grouping_increment.csv` uses uniform marginal laws and e = 0.001. The field `width_at_unity` sums cell mass times the difference between the upper and lower extrema, before padding. The sum of the largest within-cell oscillations over all scales, weighted by cell mass, must be at least this width. Multiplying the width by `density_cap` and dividing by `derivative_floor` gives `rhs_floor`, a lower bound on the **right-hand side** of the oscillation estimate in Section 3.5. It does not bound the actual probability from below. The derivative is from pair 26 of [margin_screen.csv](../../results/margin_screen/margin_screen.csv). The four columns in percentage points subtract the full-record probability interval from the grouped interval in [order_probability.csv](../../results/order_probability/order_probability.csv), using opposite endpoints. The maximum over couplings and the independent probability are treated separately. The grouped event allows a different compatible placement for each scale pair.

## Interpolation and local increments

- `interpolation.csv` evaluates the twelve [preload maps](../../data/source_metadata.json) on all cycle endpoints. PWL31 uses linear interpolation. PCHIP uses the shape-preserving piecewise cubic Hermite interpolant directly. The global cubic minimizes the unweighted sum of squared residuals at 31 knots. Damage uses the corrected stress ranges. Changes are 100 times the damage ratio A/B minus 100. The last field lists thresholds in percent whose decision changes from PWL31. The [input sensitivity calculation](../input_sensitivity/README.md) reconstructs these three cases from per-history counts and weights, and also evaluates the 61-knot piecewise-linear approximation.
- `cubic_residuals.csv` reports the root mean square and maximum absolute residual over 31 raw signed stress ordinates. The two increment errors subtract the tabulated increment from the fitted increment. `increment_contrasts.csv` compares the half-preload increment minus the nominal increment at 200–400 and 400–600 kN. All values use signed MPa before stress correction. An increment is the upper-force stress minus the lower-force stress. The moment in kN m equals the force in kN times 168.3 m.

## Asymmetric first tie

`asymmetric_onset.csv` uses a unit fatigue knee and unit damage at the knee. Two cycles [0, 1] and [1, 2] have masses 1 and 32. The response increments are (2/0.9, 0) and (0, 4^(−1/5)/1.1). With opposing scales 0.9 and 1.1, both damages are eight and the derivatives are 24/0.9 and 40/1.1.

For normalized excess λ = 1 − 0.1/e, the equality curve satisfies (scale<sub>+</sub>/0.9)³ = (scale<sub>−</sub>/1.1)⁵. The calculation integrates the two marginal tails under independence and minimizes their sum over cuts, including the two endpoints, for the maximum. The field `coefficient` gives the analytical leading coefficient. Dividing the probability by λ raised to the given exponent yields `scaled_probability`. The final column gives the absolute relative difference from the leading coefficient. All probabilities and relative errors are fractions.

