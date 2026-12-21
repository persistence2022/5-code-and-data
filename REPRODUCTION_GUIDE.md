# Reproduction guide

Article: When do grouped rainflow cycles preserve fatigue damage rankings under uncertain stress calibration?

Use this guide from the root of the extracted package. The [data dictionary](data_dictionary.md) describes units, fields, uncertainties and outcome definitions. The article and Supplementary Information give the mathematical definitions.

## Environment and dependencies

The numerical study used MATLAB R2024b, version 24.2.0.2712019, on 64-bit Windows (`PCWIN64`) with ordinary double precision. The original-response calculations used seed 20261013 and the `twister` generator. Response-update construction uses seed 20261014. The original-response, response-update and differential-scale campaigns used eight computational threads. The probability frontiers used eight threads. The derivative screen, coupling limits, fixed placements and weight assignments used four. Independent Bernstein verification used one thread.

Core interval calculations use base MATLAB operations. Positive-rule reconstruction uses `lsqnonneg` and an available Optimization Toolbox licence. Reconstruction of cycle records from the source histories uses `rainflow` from Signal Processing Toolbox. MATLAB and its toolboxes are not distributed with this package.

The NumPy checks use Python 3.12.14 and NumPy 2.3.5 (`requirements.txt`). The complementary checks below used a separate Python 3.12.14 environment with NumPy 2.5.5, SciPy 1.18.1 and openpyxl 3.1.5 (`requirements_probability.txt`). To install a set of dependencies, run `python -m pip install -r requirements.txt` or `python -m pip install -r requirements_probability.txt` in the corresponding environment. The scripts use ordinary Python assertions. Leave optimization disabled.

MATLAB draws the quantitative figures. Microsoft PowerPoint draws Fig. 1, Fig. S9 and the graphical abstract. Adobe Illustrator embeds the fonts in MATLAB PDFs. The [artwork instructions](artwork_sources/README.md) list the graphics dependencies. The core calculations do not invoke the drawing applications. Use separate Python environments for the numerical checks and the artwork tools. The optional [thesis comparison](extensions/legacy_comparison/README.md) uses PyMuPDF only when reading the thesis PDF.

To compare the inputs, results, scripts and drawings with the distributed bytes before running, use `python -B scripts/verify_distribution.py`. The check reads [the SHA-256 list](file_digests.csv) and ignores outputs added later. A mismatch requires a fresh, byte-preserving checkout or extraction. Keep the supplied `.gitattributes` when cloning on Windows to prevent changes to line endings.

## Working copy, paths and outputs

Use a complete independent copy of the package. Keep the supplied `data`, configuration and completed result directories unchanged. Set the current directory to the package root for the commands below. Each reproduction needs a fresh identifier containing letters, digits, underscores or hyphens. An identifier is a directory name, not a full path, for `run_analysis` and `run_all`.

The core MATLAB entries determine the package root from their installed locations. `run_analysis` is the combined entry. It dispatches original-response modes to `run_all` and invokes the response-update, independent-extrema and response-scale extensions directly. The core `joint` mode evaluates the ideal preloaded-joint benchmark. The separate joint archive/response uncertainty entry is described below.

| Analysis | Main entry or mode | Output location |
|---|---|---|
| Module checks and small complete workflow | `run_analysis('modules',id)` and `run_analysis('smoke',id)` | `results/<id>` |
| Original-family archive queries | `run_analysis('formal',id)` | `results/<id>` |
| External response transfer | `run_analysis('external',id)` | `results/<id>` |
| Ideal preloaded joint | `run_analysis('joint',id,formal_id)` | `results/<id>` |
| Signed interpretation and threshold queries | `interpretation` and `threshold` modes with `formal_id` | `results/<id>` |
| Exact response-slope allocation | `run_analysis('mechanism',id)` | `results/<id>` |
| Prescribed response changes | `run_analysis('future_response',id,'full')` | `extensions/future_response/results/<id>` |
| Full-domain Bernstein verification | `run_analysis('independent_extrema',id,'campaign')` | `extensions/independent_extrema/runs/<id>` |
| Differential response-scale margins | `run_analysis('scale_robustness',id)` | `extensions/scale_robustness/results/<id>` |
| Matched scale factors, Table S13 | `run_analysis('scale_dependence',id)` | `results/<id>/scale_dependence.csv` |
| Joint archive and response-scale bounds | `run_joint_uncertainty(output_directory)` | Specified fresh directory |
| Independent slope-allocation integration | `extensions/independent_slope_gauss/verify_gauss_allocation.py --root . --output output_directory` | Specified fresh directory |
| Source partition and representative points | `source_groups` | `results/<id>` |
| Full-cycle thresholds and margins with uncertain weight assignments | `weight_assignment` | `results/<id>` |
| Threshold bounds with shared history weights and fixed groups | `weight_linked` | `results/<id>` |
| Probability of losing the ordering | `order_probability` | `results/<id>` |
| Lower dependence bound and local probability coefficients | `coupling_limits` | `results/<id>` |
| Loss probabilities for fixed cycle positions | `fixed_placement` | `results/<id>` |
| First-tie and derivative bounds on the probabilities | `margin_screen` | `results/<id>` |

The direct MATLAB calls use the startup environment of the current MATLAB session. They do not isolate that session's preference or temporary directories. For a separate MATLAB process with dedicated preferences and temporary files, use the portable core launcher:

```text
python scripts/run_reproduction.py modules modules_isolated --matlab "C:\Program Files\MATLAB\R2024b\bin\matlab.exe"
python scripts/run_reproduction.py smoke smoke_isolated --matlab "C:\Program Files\MATLAB\R2024b\bin\matlab.exe"
python scripts/run_reproduction.py formal formal_isolated --matlab "C:\Program Files\MATLAB\R2024b\bin\matlab.exe"
```

Supply the installed MATLAB executable with `--matlab` or set `MATLAB_EXE`. The launcher accepts `modules`, `smoke`, `formal`, `external`, `joint`, `interpretation`, `threshold` and `mechanism`. For `joint`, `interpretation` and `threshold`, use `--reference formal_isolated` to read that new formal calculation. The directories `work/<id>/temp` and `work/<id>/preferences` isolate temporary files and MATLAB preferences. Both the output identifier and work directory must be new. Use `run_analysis` for the remaining modes. Run calculations in a working copy. Keep local `work` and `evidence` directories, console logs and environment files out of shared data because they can contain machine-specific paths.

## Core calculation sequence

```matlab
addpath('code');
maxNumCompThreads(8);
run_analysis('modules','modules_new');
run_analysis('smoke','smoke_new');
run_analysis('formal','formal_new');
run_analysis('external','external_new');
run_analysis('joint','ideal_joint_new','formal_new');
run_paired_comparison('comparison_new','formal_new','external_new','ideal_joint_new');
run_analysis('interpretation','interpretation_new','formal_new');
run_analysis('threshold','threshold_new','formal_new');
run_analysis('mechanism','mechanism_new');
```

Module checks cover interval identities, reversal symmetry and thin-support archive construction. The smoke calculation evaluates the two half-versus-nominal-preload comparisons with a sixteen-cell geometric archive. The formal calculation evaluates thirty response pairs with two archive builders and three budgets, together with the two original-archive comparisons. Interpretation, direct-threshold and ideal-joint calculations receive the stated formal identifier. The paired comparison receives all three explicit source identifiers. Do not silently substitute a different completed formal run.

## Source data and numerical formats

`data_dictionary.md` is the authoritative field description. The main arrays are:

| File | Format and meaning |
|---|---|
| `data/original_cycles.bin` | 181,009 by 3, row-major little-endian float64, columns `[u,v,w]`. Ordered bending-moment endpoints are in kN m. The nonnegative occurrence mass is dimensionless and is not normalized to one. |
| `data/original_geometry.bin` | 14,981 by 7, the same encoding, columns `[u_lo,u_hi,v_lo,v_hi,mass,centre_u,centre_v]`. The support also satisfies `u <= v`. Separate JSON shape files give the array dimensions. |
| `data/source_metadata.json` | Response ordinates, roles, preload values, hotspot identities, stress factors and source metadata. |
| `data/known_coefficients_rule.mat` | The retained positive K2 rule, with an 87 by 3 endpoint/weight array. |

The original geometry's last two columns retain source centroid information. Newly constructed archives use geometric representative points. The support-and-mass extremum calculation uses the first five fields and endpoint order. A centroid constraint would define a different information class. This scientific distinction is developed in Supplementary Section S1.

The `pre` metadata list selects twelve active PRELOAD responses and uses one-based MATLAB indices. The loader applies the response orientation and stress factor once. Do not apply them again to a loaded response. The six `my` maps determine the source partition. The `mz` maps do not enter the computations. The nominal curve at each hotspot is the beta-equals-one curve in the same preload workbook.

`data/source_originals` contains 342 integrated aeroelastic histories, three occurrence-weight sources, the finite-element preload workbook and 186 construction ordinates with their cell addresses. The manifest and `data/derived_provenance` link these records to the finite cycle measure and static stress responses. One turbine model supplies the loads for all twelve preload maps. See Section 2 and Section S5 for their provenance and the moment transformation.

`data/external/ehb` retains 28 publisher-processed monotonic experimental records, including the excluded records. The source register identifies 24 eligible specimens, channel definitions and exclusions. The response-transfer analysis uses fitted monotonic maps and prescribed synthetic endpoint pairs. The source and licence are stated in `data/external/README_sources.md` and must be retained.

## Signatures, cached results and acceptance

The [archived core signature](results/preload_analysis/signature.json) covers the cycle and archive arrays, shape files, response metadata, positive rule, mathematical code, configuration and launcher listed by [study_signature.m](code/study_signature.m). The [calculation protocol](config/protocol.json) retains the working title in use when the archive was computed. Its original bytes are required to reproduce the dependency signature. The article title appears at the top of this guide. Use the following check before reusing the archived `preload_analysis` results.

```matlab
addpath('code')
s = study_signature(pwd);
r = jsondecode(fileread(fullfile('results','preload_analysis','signature.json')));
assert(strcmp(s.sha256,r.sha256))
```

Extension manifests identify the inputs used by individual calculations. The package-level digest list covers the distributed files separately.

For `modules`, `smoke` and `formal`, a completed core run is immutable. An unfinished core run can resume only with the same mode and signature. Nonempty unsigned output is rejected. The portable Python launcher requires a new identifier even when the MATLAB core could resume an unfinished run. External-response, ideal-joint and extension entries require fresh outputs. Never delete a completion marker to force reuse of a completed calculation.

Result equality concerns scientific arrays, geometry, witnesses and declared normalized discrepancies. Wall-clock timing, serialization bytes, completion timestamps and logs need not match across machines. A successful process exit is not by itself the numerical acceptance result. Inspect each analysis summary, casewise flags and reported criterion. The main normalized numerical criterion is `1e-10`. Six analytic Gauss secant fixtures use `1e-12` relative tolerance. Exact zero controls are retained. Compare repeated timings on the same hardware under the same thread settings.

## Extended calculations and independent checks

```matlab
addpath('code');
maxNumCompThreads(8);
run_analysis('future_response','response_new','full');
addpath(fullfile(pwd,'extensions','future_response'));
future_reference_conditions('reference_new','response_new');
future_response_timing('timing_new','response_new');
future_warning_recheck('diagnostics_new','response_new');
maxNumCompThreads(1);
run_analysis('independent_extrema','bernstein_new','campaign');
run_analysis('independent_extrema','supplement_new','supplement');
run_analysis('independent_extrema','flagged_new','warnings');
maxNumCompThreads(8);
run_analysis('scale_robustness','scale_new');
run_analysis('scale_dependence','fixture');
run_analysis('scale_dependence','dependence_new');
addpath(fullfile(pwd,'extensions','joint_uncertainty'));
run_joint_uncertainty(fullfile(pwd,'results','joint_information_new'));
```

For Section S8.5, the fixture tests a polynomial with an interior stationary point, an isolated fifth power, a knee crossing and a zero contrast. The full calculation uses the eight amplitudes from `extensions/scale_robustness/protocol.json`, all positive-mass cycle data and the twelve responses selected by `pre` in the source metadata. It is deterministic and uses no fitted inputs beyond those in the distributed response maps. The common multiplier is global across cycles. The separate multipliers also remain constant across cycles, but may take different values for the two responses.

Use the full response calculation for the timing comparison. The timing entry reads the frozen archives and rebuilt rule from `response_new`. It records the repeated measurements and their summaries in `extensions/future_response/results/timing_new`. The response-update entry also accepts the short `smoke` mode. Independent-extrema module checks use mode `modules`. Supplementary Sections S8.1–S8.3 define the three extensions. Section S8.4 treats joint grouping and scale effects (Fig. S8). Its entry evaluates the scale corners, local grids and flagged cells. Section S8.5 compares common and separate scales at fixed loading (Fig. S9 and Table S13).

```text
python extensions/future_response/independent_check.py response_new
python extensions/scale_robustness/verify_scale.py scale_new
python scripts/verify_dependence.py results/dependence_new/scale_dependence.csv
python extensions/joint_uncertainty/compare_retained_results.py --root . --output results/joint_information_new
python extensions/independent_slope_gauss/verify_gauss_allocation.py --root . --output results/gauss_new
```

The first two commands write into the fresh response and scale result folders. The matched-scale check uses NumPy interpolation, direct evaluation of both branches and accurate summation. It compares all 240 rows, checks the 30 bisection brackets and bounds the continuous common-scale interval with 1,024 monotonic enclosures at a relative half-width of 0.001 and 4,096 at 0.01. Errors use unscaled reference damage as the denominator and a tolerance of 1e-10. The reference input to the check is the distributed differential-scale grid and its margin table. Run `python scripts/verify_dependence.py` without arguments to check the distributed matched-scale results.

The joint Python command independently integrates the complete cycle measure and compares retained tasks. It uses the output directory from the joint MATLAB entry. The Gauss command requires a new directory and independently reconstructs twelve state allocations and 360 interval contributions. It computes ranges from segment overlaps and integrates the branch derivative using knee-split three-node Gauss quadrature. Production values are read only for comparison. Each extension README specifies its result fields and comparison normalizations.

The separate `verification/boundary_extrema` reference contains 96 designed and 24 flagged cases. From that directory run:

```text
python verify_boundary_cases.py --output boundary_new
```

This independently reconstructs mathematical extrema in Python and compares them with retained MATLAB bounds. It does not execute MATLAB. The benchmark README identifies its numerical criterion and outputs. The full-domain Bernstein calculation is a different validation and has its own 44-case primary campaign and separate diagnostic sets.

## Upstream reconstruction

The data-preparation entries reconstruct supplied derived data without replacing source records. Each example below uses a new output directory.

```matlab
addpath('height_sensitivity');
recount_height_cycles(fullfile(pwd,'results','height_cycles_new'));
```

```text
python height_sensitivity/recompute_height.py --cycles results/height_cycles_new --output results/height_damage_new
python external_preprocessing/rebuild_models.py --output results/external_fits_new
python k2_rebuild/launch_rebuild.py rule_new --matlab "C:\Program Files\MATLAB\R2024b\bin\matlab.exe"
```

Rainflow reconstruction reads all 342 histories and generates the 11.5 m and interpolated 11.7 m cycle measures. Omitting `--cycles` in the independent height calculation uses the supplied per-case cycle arrays instead. External reconstruction starts with the publisher's filtered, concrete-strength-normalized monotonic records, preserves excluded observations and rebuilds the response fits. Positive-rule reconstruction uses the supplied endpoint rows and response metadata. These entries do not rerun the original integrated aeroelastic simulations or finite-element response generation.

## Source partition, assignments and order probabilities

Run the core calculation sequence first. These entries use fresh targets in `results`. For the distributed inputs, `formal_new` can be replaced throughout by `preload_analysis` and `threshold_new` by `threshold_decisions`. Keep both identifiers from the same calculation. The scale-margin input to the screening calculation is the supplied `extensions/scale_robustness/results/scale_sensitivity/scale_margins.csv`. The dependence bounds also read `results/scale_dependence/scale_dependence.csv`. Keep both supplied directories in the working copy. After running the two scale calculations above, check that all 30 first-tie brackets overlap, that the fresh brackets meet the bisection tolerance and that all 240 cases preserve the scale decisions.

```matlab
s = fullfile('extensions','scale_robustness','results');
a = readtable(fullfile(s,'scale_sensitivity','scale_margins.csv'),'TextType','string');
b = readtable(fullfile(s,'scale_new','scale_margins.csv'),'TextType','string');
id = {'pair_id','hotspot','beta_A','beta_B','sign','crossing_found'};
assert(height(a)==30 && isequaln(a(:,id),b(:,id)))
assert(all(a.epsilon_lower<=b.epsilon_upper & b.epsilon_lower<=a.epsilon_upper))
assert(all(b.epsilon_upper>=b.epsilon_lower & b.epsilon_upper-b.epsilon_lower<=1e-10))
c = readtable(fullfile('results','scale_dependence','scale_dependence.csv'),'TextType','string');
d = readtable(fullfile('results','dependence_new','scale_dependence.csv'),'TextType','string');
id = {'pair_id','hotspot','beta_A','beta_B','epsilon','common_resolved','free_resolved'};
assert(height(c)==240 && isequaln(c(:,id),d(:,id)))
assert(isequal(sign(c.common_min_pct),sign(d.common_min_pct)))
assert(isequal(sign(c.common_max_pct),sign(d.common_max_pct)))
```

```matlab
addpath('code')
maxNumCompThreads(8)
run_analysis('source_groups','groups_test','smoke')
run_analysis('source_groups','groups_new','full')
run_analysis('order_probability','cut_test','fixture')
run_analysis('order_probability','probability_test','smoke','formal_new')
run_analysis('order_probability','order_new','full','formal_new')
maxNumCompThreads(4)
run_analysis('margin_screen','margin_new','order_new')
run_analysis('coupling_limits','limits_fixture','fixture')
run_analysis('coupling_limits','limits_test','smoke','order_new')
run_analysis('coupling_limits','limits_new','full','order_new')
run_analysis('fixed_placement','placement_fixture','fixture')
run_analysis('fixed_placement','placement_test','smoke','order_new','limits_new','formal_new')
run_analysis('fixed_placement','fixed_new','full','order_new','limits_new','formal_new')
run_analysis('weight_assignment','assignment_test','smoke')
run_analysis('weight_assignment','weight_new','full')
run_analysis('weight_linked','linked_test','smoke','formal_new','threshold_new','groups_new')
run_analysis('weight_linked','linked_new','full','formal_new','threshold_new','groups_new')
```

The source partition uses the six construction curves. Its final leaf order binds each row to a cell. The comparison of representative points changes only the last two geometry columns. The assignment calculations preserve all cycles of a history under one weight and optimize across seeds within each of 62 loading conditions. The linked calculation holds cell boundaries and row membership fixed.

The order calculation uses the primary weights. It compares all 30 pairs on the full cycle record. For half and nominal preload it also evaluates the two grouping rules with 128 and 2,048 cells. The two marginal laws share physical nodes. Each pair of probability bounds at full resolution must lie inside the bounds at half resolution, up to rounding. Width limits in probability units are 0.00002 for the full record and 0.004 for grouped data. The screen uses the first opposing-corner tie and bounds on both damage derivatives over the physical scale interval.

The fixed-placement calculation uses the same response and geometry inputs as `order_new`. It fixes the unit-scale minimizer for each cell before varying the scales. Its three upper bounds on probability differences include numerical enclosure widths. For the packaged results replace `order_new` by `order_probability` and `limits_new` by `coupling_limits`. Use `fixed_placement` as the input name for the fixed-placement checks.

Use the environment specified in `requirements_probability.txt`. Run the first command after the height reconstruction. Omit its path to use the supplied unweighted counts.

```text
python -B scripts/check_source_chain.py results/height_cycles_new
python -B scripts/check_nested_groups.py
python -B scripts/check_order_probabilities.py results/order_new
python -B scripts/check_margin_screen.py results/margin_new
python -B scripts/check_coupling_limits.py results/limits_new results/order_new
python -B scripts/check_fixed_placement.py results/fixed_new results/formal_new results/order_new results/limits_new
python -B scripts/check_weight_assignment.py results/weight_new
python -B scripts/check_weight_linked.py results/linked_new results/formal_new results/threshold_new
```

Without path arguments these commands check the distributed data. The source check uses the history and response registers, the unweighted 11.5 m rows and independent monotone fits to the tensile data. The nesting check reads the supplied support arrays, masses and order probabilities. The probability check uses the supplied groups and compares frontier assignments, direct integration and independent edge calculations. The derivative check recomputes the one-sided extrema and integrates the triangular screens. The dependence check uses integer-capacity matching, independent root finding, integration and minimization on the limiting triangle. The placement check verifies the admissibility of every endpoint pair and evaluates all three probabilities using independent interpolation. The assignment checks read the original weights, enumerate all assignments in each condition and compare with the sorting bounds. For an independent calculation with altered inputs, regenerate the affected reference data and update their paths in a separate working copy before comparison.

## Result and figure dependencies

The README lists the authoritative result directories. `data/publication_tables/table_display_map.csv`, `figures/data` and the data dictionary map displayed records to their scientific outputs. Core query, threshold and mechanism records are in `results`. Response-update, Bernstein and response-scale campaigns retain their own extension result folders. Joint uncertainty and independent Gauss records are in `results/joint_uncertainty` and `results/independent_slope_gauss`.

The [panel index](figures/figure_data_index.csv) maps 91 panels across 12 main and ten supplementary figures, plus the five components of the graphical abstract. The 20 quantitative figures use input tables and selected MATLAB arrays. Their native FIG files retain editable objects. For publication layout, add `code` to the MATLAB path, then call `export_delivered_figures(fullfile(pwd,'publication_graphics'))` with a fresh output path. This entry reads the supplied results, recomputes the equal-damage coordinates, draws the quantitative panels and verifies the three PowerPoint sources and their vector exports before copying them.

The [artwork instructions](artwork_sources/README.md) describe how to reconstruct the structural projections, draw Fig. S9 from the calculated coordinates and obtain PDF, EMF and SVG representations. With Python and NumPy, `python -B scripts/verify_graphic_inputs.py` checks each of the two equal-damage curves at nine vertices and eight segment midpoints. The check independently evaluates all 181,009 rows, the opposing scale corners and the common-scale extrema. It also compares 12 sums of interval contributions with full-cycle damage and counts all 342 histories at both loading heights.

## Experimental data source

The external experimental source is Cabrera Duran, M., Tizani, W. and Ninic, J. (2023), *Tensile experimental data from monotonic loading on connections to concrete filled steel tubes using Extended Hollo-bolt blind bolts*, Mendeley Data, https://doi.org/10.17632/z9d3hw9szy.1, distributed under Creative Commons Attribution 4.0 International. Retain its attribution and licence information when redistributing those records.

## Sensitivity and reference calculations

Run these checks in a working copy from the package root. Use Python 3.12 with the packages in [requirements_probability.txt](requirements_probability.txt). The individual notes give any extra dependencies and input requirements.

1. Follow [input_sensitivity](extensions/input_sensitivity/README.md) for the stress-domain counts, residual cycles, interpolation, weight assignments, query pairings and convergence at the first tie. The analyses provide Table 5, Tables S16–S19 and the full-record calculations in Section S9.5. Table S16 uses the rows labelled `PCHIP` for direct Hermite interpolation and `PWL61` for the straight-line interpolation through 31 original and 30 interpolated ordinates.
2. Run `python -B extensions/ordinate_bounds/nodal_bounds.py --out results/nodal_new` for Table 6 and the remaining 27 pairs. Compare the two output files with [the retained results](extensions/ordinate_bounds/results/).
3. Follow [legacy_comparison](extensions/legacy_comparison/README.md) for Table S15 and the checks on the earlier coordinate convention. The comparison with tabulated values can be run from the supplied data. Reading the earlier thesis plots requires the separately obtained thesis.

These checks are separate from the computational timings in the article. They use the supplied histories and stress tables. They do not regenerate the upstream aeroelastic or finite-element simulations.

## Threshold decisions, stress transfer and probability bounds

From the repository root, run `python -B extensions/decision_evidence/summarize.py --output decision_evidence_results`. The [calculation notes](extensions/decision_evidence/README.md) describe the inputs, outputs and units.

## Stress scales and nodal errors

For Section 7.8 and Table 6 run `python -B extensions/ordinate_bounds/joint_radius.py --out results/joint_new` from the repository root with NumPy. The [calculation notes](extensions/ordinate_bounds/README.md) specify the two searches, rounding and field definitions for all 30 preload pairs at five amplitudes.

## Decisions for fixed placements under separate scales

Run `python -B extensions/ranking_decisions/calculate.py --output results/ranking_new` with the environment in [requirements_probability.txt](requirements_probability.txt). The calculations used Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. The [calculation notes](extensions/ranking_decisions/README.md) describe all input and output tables and the optional MATLAB R2024b calculation of the same 910 intervals. Use a fresh directory for each command.

The [classification table](extensions/ranking_decisions/results/classification.csv) uses the entire scale square for each fixed placement. The [probability increments](extensions/ranking_decisions/results/grouping_increment.csv) refer to a different question, in which each scale pair permits its own placement. The [two-cycle example](extensions/ranking_decisions/results/asymmetric_onset.csv) evaluates the leading terms with unequal derivatives.

## Signed loads, weights and constrained stress calibration

Use the Python environment specified in requirements_probability.txt from the directory containing this guide. Run each command with a fresh output path. The load coordinates use the six zero-yaw histories. The redistribution study uses the full cycle set with history labels. The calibration study uses the primary weighted cycle records.

```text
python -B extensions/load_coordinates/station_load_changes.py --output station_comparison.csv
python -B extensions/condition_weights/summarise.py --output results/conditions_new
python -B extensions/condition_weights/vertices.py --output results/vertices_new
python -B extensions/calibration_study/calibration.py --out results/calibration_new
```

Compare station_comparison.csv with extensions/load_coordinates/station_load_changes.csv, the next two directories with the results and vertices directories in extensions/condition_weights, and the last with extensions/calibration_study/results. The two forms of weight uncertainty keep different totals fixed. Table 7 constrains the original signed ordinates before the common stress correction. The rank shifts preserve the uniform marginal laws and their Pearson correlation.
