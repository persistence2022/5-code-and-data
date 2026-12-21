# Occurrence weights by loading condition

From the repository root run the following command with Python 3.12.16 and a new output directory.

```text
python -B extensions/condition_weights/summarise.py --output results/conditions_new
```

The standard library suffices. The source is [case_weight_alignment.csv](../../data/derived_provenance/case_weight_alignment.csv). The optional `--root` argument selects another copy of the repository. The [reference tables](results/) use decimal arithmetic.

- `condition_weights.csv` groups histories by design load case (including the subcase), wind speed in m/s, yaw in degrees and duration in seconds. Each of 56 conditions has six seeds. Each of six start-up and shutdown conditions has one history without a seed label. The two occurrence registers contain the same set of weights with the same multiplicities within each condition. The distinct count, minimum, maximum, sum and arithmetic mean refer to these unnormalised entries. `register_differences` counts histories whose entries differ between registers.
- `dlc_weights.csv` combines the conditions into five design load cases, pooling subcases 2.4a, 2.4b and 2.4c. The primary allocation uses the recorded equal weights within each condition (`weight_total`). Its sum can differ slightly from the raw sum through rounding. The percentage share divides the primary sum by the total across all 342 histories. This gives the probability of drawing a history in the corresponding condition or load case, with no additional duration factor.

## Redistribution across operating conditions

```text
python -B extensions/condition_weights/vertices.py --output results/vertices_new
```

This calculation uses NumPy 2.5.5 with Python 3.12.16, [the cycle records](../../height_sensitivity/inputs/cycles115.bin) and [the response tables](../../data/source_metadata.json). Each row of the binary input contains four little-endian doubles giving the two moment endpoints in kN m, the cycle multiplicity and the one-based history index in the alignment table. Linear interpolation and the tabulated correction give stress ranges in MPa. Each scaled range is evaluated under the two-branch FAT90 law. Damage and damage differences are dimensionless per draw.

Each vertex assigns all the DLC 1.2 occurrence mass to one wind speed and yaw combination. The six seeds at that combination have equal shares. Other load cases retain their primary weights. The 27 vertices span all reallocations with these constraints. They are deterministic scenarios and carry no sampling probabilities.

[vertices.csv](vertices/vertices.csv) gives the damage of the state with higher damage at unit scales minus that of the other state. For an amplitude of 0.05%, for example, their adverse multipliers are 0.9995 and 1.0005. At TC1-18 the half-preload state has the higher damage at unit scales. At TC2-18 nominal preload has the higher damage. Each percentage divides the adverse difference by the unscaled nominal-preload damage at that vertex and multiplies by 100.

[vertex_summary.csv](vertices/vertex_summary.csv) counts preserved, reversed and tied orderings at the adverse corner. A reversal or tie there permits equality somewhere within the calibration box by continuity. A positive contrast there ensures strict order throughout by monotonicity. The contrast is linear in the allocation. Its relative value for any mixture is a weighted average of the vertex percentages, with weights proportional to the mixture coefficients times their positive reference damages. Both extrema therefore occur at vertices.
