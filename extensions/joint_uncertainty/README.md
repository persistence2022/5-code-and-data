# Joint archive-information and response-scale analysis

This extension combines labelled archive support and masses with two independent positive global scale factors for a pair of monotone response maps. It uses the supplied fatigue kernel, retains its knee and computes separate scale corners for the lower and upper damage contrast. All displayed contrasts use the nominal unscaled reference damage as a fixed denominator.

The radius values 0, 0.0005 and 0.001 correspond to 0%, 0.05% and 0.10%. They define deterministic perturbations. The exploratory grid was selected after the response-scale sign margins had been evaluated. It is not a measured uncertainty distribution.

Run from the package root with MATLAB R2024b. Put these files in `extensions/joint_uncertainty`, choose a fresh output directory and retain all supplied inputs:

```matlab
root=pwd;
addpath(fullfile(root,'extensions','joint_uncertainty'));
out=fullfile(root,'results','joint_information_scale_new');
run_joint_uncertainty(out);
```

The primary matrix has 24 rows: geometry and response-informed archives, 128 and 2048 cells, two hotspots, and three scale radii. Each row invokes both response-scale corners. The bounds include the existing numerical padding. The full 181009-row cycle measure is also evaluated at both corners and on a 5-by-5 global scale grid. The validation entry checks feasible 5-by-5 endpoint grids in every archive cell and compares all flagged root cells with the supplied full-polynomial solver. Both solvers share the boundary decomposition.

With Python 3.12.14 and NumPy 2.3.5, the independent endpoint interpolation and fatigue integration check, together with complete retained-task comparisons, can be run as:

```text
python extensions/joint_uncertainty/compare_retained_results.py --root . --output results/joint_information_scale_new
```

The timing comparison uses the supplied `extensions/future_response/results/query_timing` records. Their scope is a complete batch of 20 response pairs and 60 thresholds, with seven repetitions. Archive intervals, K2 point estimates and full-cycle sums have different information and output semantics.

Data sources and third-party attribution are inherited from the package README, data dictionary and source registers. No source observations, archive partitions, fatigue parameters or original result files are modified.
