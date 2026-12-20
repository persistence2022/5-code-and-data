# Nodal errors and the first attainable tie

Run the following command from the root of Data and Code with Python 3.12 and NumPy. Use a new output directory and leave assertions enabled.

```text
python -B extensions/ordinate_bounds/nodal_bounds.py --out results/nodal_new
```

The input consists of 181,009 weighted pairs in data/original_cycles.bin and the twelve PRELOAD maps in data/source_metadata.json. Unit scales and primary history weights are held fixed. The maximum allowed absolute error applies to each signed ordinate before stress correction. Each knot and each curve may move separately. This is a deterministic box of possible errors.

The algorithm combines the linear interpolation weights at both ends of each cycle before taking the sum of their absolute differences. The resulting range error gives a sufficient test for strict ordering. A separate search changes both curves along the signed baseline gradients and checks the perturbed stresses directly by interpolation. The search interval preserves the orientation of every curve because its upper endpoint is less than half the smallest adjacent stress difference. Both searches take 32 bisection steps. Bounds are evaluated in double precision. Values in Table 6 are rounded outwards.

* In results/radii.csv, pair_S12 follows the order of Table S12. beta_A and beta_B are the two fractions of nominal preload. baseline_change_pct equals 100 times the ratio of damage A to damage B minus 100. safe_MPa is a lower bound on the smallest radius admitting a tie. witness_MPa is an upper bound. The last two columns are the sufficient-test and witness contrasts divided by the higher baseline damage, respectively. Residuals close to zero are sensitive to rounding.
* In results/witnesses.csv, each pair has two blocks of 31 ordinates at My_kNm in kN m. The curve name identifies the state. signed_stress_MPa gives the signed perturbed stress before correction. These curves describe admissible scenarios. They are not new finite-element results.

The finite error box and the separate scale uncertainty in Section 7.6 describe different questions. The magnitudes here do not estimate the errors in any physical model.

## Joint variation of stress ordinates and response scales

Run the following command from the same directory to reproduce the joint calculation in Section 7.8 and Table 6.

~~~text
python -B extensions/ordinate_bounds/joint_radius.py --out results/joint_new
~~~

Each amplitude defines two scale intervals centred on one. Both multipliers act after the nodal perturbations and stress correction. The lower scale for the higher-damage state and the upper scale for the lower-damage state minimize the contrast. The sufficient test uses the absolute row sums of the interpolation differences. A feasible pair of maps follows the same directions as in the unit-scale analysis. Each search uses 30 bisections. The upper endpoint is increased by 0.000000001 MPa before recomputing damage by linear interpolation. If the scale corner alone permits a tie or reversal, the critical radius is zero.

The 150 rows in results/joint_radii.csv give 30 comparisons in Table S12 order at each of five scale amplitudes. The amplitude_pct field is the half-width in percent. The safe_MPa and witness_MPa fields bracket the minimum radius admitting a tie. The perturbation field distinguishes a scale-only reversal, unit-scale nodal perturbations and joint perturbations. The opposing_gap_over_higher field gives the signed damage gap at the witness divided by the unperturbed higher damage. For a specified radius, a safe bound strictly larger than the radius guarantees the ranking. A witness at or below it permits a tie. Intermediate values leave the test undecided.
