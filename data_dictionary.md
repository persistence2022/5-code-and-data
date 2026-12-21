# Data dictionary for the numerical reproduction package

This dictionary describes the delivered input arrays and the authoritative result files. Paths in this document are relative to this Data and Code package. Publication table filenames retain their stable source identifiers; their current display numbers are listed in `data/publication_tables/table_display_map.csv`. Preserve full-precision numerical files; rounded manuscript values are presentation values.

## 1. Interpretation and independent units

- The 181,009 weighted rainflow records come from 342 bending-moment histories at 11.5 m. Integrated aeroelastic load simulations used a 5.5 MW turbine and an equivalent tubular model of its lattice support. Each row represents an ordered endpoint pair. The nonnegative row mass already includes the case occurrence weight and full/half-cycle multiplicity.
- The original response family used by the present calculations consists of twelve PRELOAD maps: six preload fractions at each of two hotspots. The nominal comparison belongs to the same PRELOAD family. The six `MY` curves select the source partition. The six `MZ` maps are retained for identification.
- External specimen files describe 28 monotonic tensile tests, grouped as fourteen parameter pairs. Twenty-four specimens from twelve groups enter the fitted-response calculations. They come from a shared experimental source and are not cyclic fatigue observations. Their synthetic endpoint measures are specified independently of the experimental row counts.
- Ideal-joint endpoints, loads and responses are analytically constructed controls. The 8,256 endpoint pairs are a prescribed measure, not observed repeated tests.
- `true`/`false` or 1/0 fields are logical flags. A numerical-containment pass, a strict sign decision and physical-model validation are distinct meanings. `resolved=false` means the reported interval did not yield a strict positive or negative sign; it does not itself mean the numerical enclosure failed.

## 2. Original-family input files

| File | Actual layout | Meaning and units |
|---|---|---|
| `data/original_cycles.bin` | 181,009 × 3, little-endian float64, row-major | Columns `[u, v, w]`: ordered lower and upper bending-moment endpoints in kN m; dimensionless occurrence/cycle mass. `u <= v`, `w >= 0`. The pooled mass is not normalized to one. |
| `data/original_cycles_shape.json` | `[181009, 3]` | Rows and columns for the binary input; no header is embedded in the binary file. |
| `data/original_geometry.bin` | 14,981 × 7, same encoding | `[u_lo, u_hi, v_lo, v_hi, mass, centre_u, centre_v]`. Bounds and centres are in kN m; mass is dimensionless. The allowed support is the rectangle intersected with `u <= v`. |
| `data/original_geometry_shape.json` | `[14981, 7]` | Binary array dimensions. |
| `data/independent_MY_cycles.npy` | 181,009 × 3, NumPy float64 | Independently exported ordered endpoints and weights with the same column meanings. This is retained for readback verification; `load_study_inputs.m` loads `original_cycles.bin`. Corresponding rows agree to export-roundoff precision rather than bit identity (maximum endpoint difference 1.4552e-11 kN m and weight difference 6.9389e-18). |
| `data/known_coefficients_rule.mat` | MATLAB MAT file; `q` is 87 × 3 | Columns `[u, v, w]` in kN m, kN m and positive dimensionless mass. This is the retained K2 quadrature for its admitted response-coefficient family. Rebuild entries are `k2_rebuild/code/run_k2_rebuild.m` and `k2_rebuild/launch_rebuild.py`. |
| `data/source_metadata.json` | JSON object described below | Exact response coordinates, role indices, range-law options and provenance metadata. |

For the original archive, the last two geometry columns retain source centroid information. For newly built archives they are geometric representatives. The mass/support extrema use the first five columns and the endpoint-order restriction; they do not add a first-moment constraint from the centre columns. The derivative interval baselines use representative coordinates as specified in the analysis code.

### 2.1 Response metadata

`curves` has 24 entries. Each entry contains `name` (stable source role and hotspot label), `family` (`MY`, `MZ`, or `PRELOAD`), `hotspot`, `preload` (dimensionless preload fraction), `x` (bending moment in kN m), `y` (stored signed hotspot stress ordinates in MPa), and `stressFactor` (dimensionless multiplier). The arrays have matching lengths. The loader forms the working monotone stress ordinate as `y * sign(y(end)-y(1)) * stressFactor`; do not apply either operation a second time. The role indices `my`, `mz` and `pre` are **one-based MATLAB indices**, respectively 1–6, 7–12 and 13–24. All paired preload comparisons use `pre`. Only construction of the 14,981-cell geometry uses `my`.

`savedDamage` stores dimensionless source damage values aligned with the 24 curve entries. `rowsPerLeaf` is the original assignment count for each of the 14,981 archive cells; it counts endpoint rows, not independent specimens. `nOriginalCycleRows` equals 181,009. `binaryFormat` describes serialization and `baseline` identifies the original source package.

`options.sn` contains `FAT=90` MPa, `Nref=2000000`, `Nknee=10000000`, slopes `m1=3`, `m2=5`, and `cutoff=false`. Cycles below the knee retain the stated power-law contribution; no fatigue-limit truncation is introduced. The source grouping reads `options.tolerances`, `options.batchSize` and `options.maxLeaves`. The matched-budget study reads its parameters and numerical criteria from `config/`.

## 3. Public external response source

The dataset source is Cabrera Duran, M., Tizani, W. and Ninic, J. (2023), Mendeley Data, DOI `10.17632/z9d3hw9szy.1`; associated article DOI `10.1016/j.dib.2024.111088`. The supplied data are covered by CC BY 4.0. The source publication describes filtering and concrete-strength normalization; these files should not be called untouched instrument streams.

### 3.1 Unchanged publisher CSV files

`data/external/ehb/<sample_id>.csv` contains 28 files. The first three rows describe the specimen, date and acquisition method; row 4 is the channel header. Numeric acquisition rows begin at source row 5. Columns 1–5 are `LVDT1`, `LVDT2`, `Pot1`, `Pot2`, and `Load`; a sixth trailing empty CSV field may be present. The four displacement channels are in mm, and total connection force is in kN. Row order is acquisition order. There is no time column. `Pot1` and `Load` are the only fitted channels. The source contains signed displacements, duplicate displacement values and recorded invalid cells; do not silently coerce those cells to zero.

The fourteen groups are `BG10.9`, `C20`, `C40`, `C80`, `D20`, `G180`, `G80`, `P100`, `P180`, `P260`, `demb106`, `demb66`, `u18.8` and `u47.6`, each with specimen suffixes `-1` and `-2`. Pair A is specimen `-1`; pair B is `-2`. The `demb66` and `demb106` groups are retained as source records but excluded from fitting for the documented force-scale and displacement-channel conflicts. Baseline aliases `u30`, `G140`, `demb86`, `BG8.8` and `D16` refer to C40 and do not introduce additional tests.

### 3.2 Row-preserving extracted CSV files

`data/external/ehb_extracted/<sample_id>.csv` preserves the source row order and all groups, including excluded ones.

| Exact column | Unit | Meaning |
|---|---|---|
| `source_row` | row index | One-based row number in the publisher CSV, including its four header rows. |
| `column_face_LVDT1_mm` | mm | Column-face displacement channel 1. |
| `column_face_LVDT2_mm` | mm | Column-face displacement channel 2. |
| `loaded_end_Pot1_mm` | mm | Loaded-end displacement used in fitting. |
| `unloaded_end_Pot2_mm` | mm | Unloaded-end displacement, retained for provenance/QC. |
| `load_kN` | kN | Recorded total connection force. |
| `record_status` | categorical | Source-cell numeric-validity status; inspect status and source cell together. |

### 3.3 Fitted response JSON

`data/external/ehb_monotone_models.json` contains `curves` (24 included specimens) and `protocol_sha256`. Each curve stores `sample_id`, `group`, `replicate` and `knots`. Under `knots["33"]` and `knots["65"]`, `x_mm` is the full individual displacement domain and `P_kN` is the monotone fitted connection load. Additional fit metrics preserve the corresponding preprocessing checks.

Fits retain the original-row prefix through the first global maximum load; they then select finite Pot1/load values and nonnegative Pot1, stably sort by Pot1, average duplicate coordinates with their counts, apply count-weighted isotonic regression, and interpolate to 33 or 65 equally spaced knots. A paired query restricts both fits to their common displacement domain, inserts exact common endpoints and divides displacement by the common maximum. Thus `x` in an external archive or query response is dimensionless, while the JSON `x_mm` remains in mm. Knot counts refer to the full individual fit before common-domain restriction.

The external range is `[P(v)-P(u)]/100 kN`. The dimensionless query function is its fifth power up to one and third power above one. The MATLAB implementation rescales stress/range coordinates and multiplies the FAT90 kernel by 10^7 to realize the same dimensionless function. `J_A`, `J_B` and their contrasts have no physical fatigue-life unit. The 129-coordinate and 257-coordinate measures contain 8,256 and 32,896 strictly ordered pairs, respectively, with equal weights summing to one.

Source identities, dimensions, exclusions, missing cells and source hashes are recorded in `external_preprocessing/provenance/frozen_ehb_conditions_units_qc.csv` and the publication export `data/publication_tables/external_source_register_28.csv`. `data/external/README_sources.md` records the delivered source, attribution, licence and portable preprocessing entry.

## 4. Core result fields and conventions

The authoritative campaigns are `preload_analysis`, `external_transfer`, `ideal_joint`, `damage_attribution`, `threshold_decisions`, and `slope_allocation`.

| Fields | Unit / interpretation |
|---|---|
| `case_id`, `archive_key`, `group`, `hotspot`, `domain` | Identifiers; preserve literal spelling and underscores. `geometry_` and `decision_` case prefixes identify archive builders. |
| `beta`, `beta_A`, `beta_B` | Dimensionless preload fraction. For original paired cases, A is the lower-preload state and B the higher-preload state. |
| `boxes`, `requested_boxes`, `actual_boxes` | Archive cell count, not number of specimens or cycles. |
| `direct_A`, `direct_B`, `damage_A`, `damage_B`, `damage`, `reference_damage` | Dimensionless FAT90/Miner sums for the specified finite measure. |
| `J_A`, `J_B` | Dimensionless external-response functionals; interpretation differs from physical damage. |
| `difference`, `direct_difference`, `slope_attribution`, `k2_difference` | A-minus-B functional or damage difference, dimensionless. |
| `change_pct` | `100 * (A-B) / B`, percent; not a decimal relative change. |
| `separate_lower/upper`, `standard_lower/upper`, `shared_lower/upper`, `sharp_lower/upper` | Dimensionless contrast bounds after the declared numerical padding. Methods are separate-component, conventional derivative, shared derivative, and complete finite-boundary extrema. |
| `separate_width`, `standard_width`, `shared_width`, `sharp_width`, `width_over_DB` | `(upper-lower)/direct_B` (or `/J_B` for external queries); dimensionless fractions, not percentages. |
| `*_resolved`, `resolved` | Strict sign flag: lower > 0 or upper < 0. Neither an interval containing zero nor exact [0,0] counts as a strict sign decision. |
| `wrong_sign` | A reported strict interval sign disagrees with the direct target. False is not a substitute for checking containment. |
| `violation_normalized`, `normalized_violation`, `aggregate_violation` | Nonnegative aggregate enclosure excess in the normalization specified in the corresponding MATLAB entry and SI. Zero means no recorded excess. |
| `witness_violation`, `local_witness_violation`, `local_sharp_violation` | Maximum sampled local-bound excess in the stated local normalization. A grid check is a numerical control, not a proof over every interior point. |
| `witness_passed`, `valid_all`, `passed` | Boolean outcomes of the entry's explicit numerical criteria; retain their exact scope. |
| `witness_count`, `witness_points`, `root_warning_boxes` | Counts of evaluated local witness points or cells with root warnings. |
| `padding` | Dimensionless aggregate roundoff allowance used in the original-family enclosure. |
| `seconds`, `build_seconds`, `interval_seconds`, `sharp_seconds`, `direct_seconds`, `k2_seconds`, `*_seconds_descriptive`, `direct_sharp_seconds` | Wall-clock seconds from the recorded runtime. Only the specified repeated paired campaigns support timing comparisons. |
| `payload_bytes`, `minimal_mass_support_bytes`, `file_bytes`, `serialized_bytes` | Byte counts. Payload, five-field minimal information and MATLAB serialization sizes are distinct. |
| `mass_relative_error`, `maximum_membership_violation`, `all_assigned` | Archive mass discrepancy, endpoint-support membership discrepancy in coordinate units, and assignment-completeness flag. |
| `schema`, `information_class` | Stored record and admitted-information descriptions. |

### 4.1 Original-family query and timing records

`results/preload_analysis/query_results.csv` has 182 rows: 30 pairs evaluated with two builders and three budgets, plus two original-archive examples. `k2_error_nominal` is absolute K2 contrast error divided by direct reference damage. `timing_repetitions.csv` stores hotspot, within-campaign repetition number, method and seconds; repetitions measure computation, not population sampling. `archive_builds.csv` records the six newly built archives and their storage/assignment checks.

### 4.2 External response records

`results/external_transfer/query_results.csv` has 24 rows (12 specimen pairs × two archive budgets). `sensitivity.csv` has all twelve groups. `common_max_mm` is the pair's common physical displacement limit. `J_A_33_129`, `J_B_33_129`, and `difference_33_129` are the baseline; `difference_65_129` changes only response resolution; `difference_33_257` changes only the endpoint measure. `knots_change_normalized` and `measure_change_normalized` divide the absolute contrast shift by baseline `J_A+J_B`; multiply these fractions by 100 only when displaying percent. The two `*_sign_agrees` flags compare direct contrast signs with the baseline.

### 4.3 Ideal-joint records

The prescribed model has stiffness factor C=0.2, bolt area 1000 mm², preloads 60/80/100 kN and separation loads 75/100/125 kN. `response_curves.csv` stores each piecewise-linear knot's `preload_kN`, `separation_kN`, `load_kN`, `bolt_force_kN` and `stress_MPa`. `query_results.csv` contains four primary queries over 0–200 kN. `zero_change_controls.csv` contains two controls over 0–50 kN. The control flags `direct_zero_exact` and `raw_sharp_zero_exact` test exact direct and unpadded local zero; padded aggregate strict-sign flags can remain unresolved. `analytic_range_checks.csv` stores direct damage, maximum MPa range, relative analytic discrepancy and the three cycle-category counts. `mechanical_continuity.csv` records relative continuity residuals and their acceptance flags.

### 4.4 Threshold records

`results/threshold_decisions/threshold_comparison.csv` contains 4,368 rows: 182 cases × three thresholds × two formulations × four methods. `threshold_pct` is -0.5, 0 or +0.5 percent; the multiplicative decimal threshold is this field divided by 100. `construction` denotes `direct_functional` or `separate_combination`, **not** the archive builder. The target is `direct_target = (D_A-D_B) - threshold_pct/100 * D_B`. `lower`, `upper` and `B_lower_from_archive` are dimensionless damage bounds. `relative_denominator_positive` tests that the latter is positive. `sharp_nesting_violation` compares sharp direct and combined intervals. `zero_threshold_reused_current_formal` records the explicit reuse of matching ordinary-contrast results at zero.

`results/damage_attribution/threshold_decisions.csv` contains 2,184 combinations of ordinary contrast and reference intervals. Use `results/threshold_decisions/threshold_comparison.csv` for comparisons between formulations. `response_diagnostics.csv` contains twelve nominal comparisons: `positive_contribution` and `negative_contribution` are signed cycle-level damage sums; `weighted_mass_positive_change` and `weighted_mass_negative_change` are cycle masses, not specimen proportions; `damage_from_ranges_above_knee` is the absolute dimensionless contribution above the range-law knee; `max_range_MPa` is in MPa.

### 4.5 Mechanism records

`results/slope_allocation/mechanism_summary.csv` contains all twelve preload-to-nominal comparisons, including identity controls. `all_domain_weak_increase/decrease` are checks on the response-difference slope sign over the entire response domain. The count fields retain positive and negative slope intervals. Positive/negative cycle and interval contributions use signed damage contributions, so negative terms retain their sign.

`interval_attribution.csv` has 360 rows. `interval` is the ordered response interval index. `load_lo_kNm` and `load_hi_kNm` are in kN m; `slope_A_MPa_per_kNm`, `slope_B_MPa_per_kNm` and `slope_difference_MPa_per_kNm` are MPa/(kN m); `sensitivity_K_kNm_per_MPa` has reciprocal slope units. Their product is `damage_contribution`, dimensionless. `contribution_pct_DB` and `cumulative_change_pct` use direct nominal damage as denominator and are percentages. `response_differences.csv` has 372 rows; `load_kNm` is in kN m, all four `*_MPa` columns are in MPa, and `centred_difference_MPa` subtracts the difference at zero load. The summary reconstruction/secant/range/offset errors are the normalized control quantities defined in `run_response_mechanism.m`, not uncertainty confidence intervals.

## 5. Publication-oriented full-record exports

This package’s `data/publication_tables/` directory contains full-precision tables and long-form record exports; the authoritative campaign files remain in `results/`. `Table_S8_height_sensitivity.csv` supplies **Table S8** and distinguishes individual damage shifts (%) from differences between paired relative changes (percentage points). `Table_S9_response_fit_sensitivity.csv` supplies **Table S9** and contains all twelve external sensitivity rows. `data/publication_tables/table_display_map.csv` maps each table to its numerical source. `original_decision_records_728.csv`, `external_decision_records_96.csv` and `ideal_joint_decision_records_24.csv` expand the four interval methods and add an explicit `decision_label`. `threshold_decision_records_4368.csv` retains the whole threshold matrix and adds builder/stratum/label fields. `threshold_groups_21.csv` reports all groups and explicit unresolved case IDs. A `decision_label` is `positive`, `negative`, `exact_zero` or `unresolved`, with the strict definitions in SI S7.3. `both_construction_excluded` requires both original preload states in {0.5,0.7,0.9}; it is not a claim that those responses were previously unobserved by the researchers.

## 6. Serialization, missing values and safe reuse

MAT files retain MATLAB structures, per-cell intervals, root information, arrays and reference measures; query CSV files provide the portable tabular interface. JSON summaries describe numerical outcomes. The core signature and input manifests identify dependencies. The [reproduction guide](REPRODUCTION_GUIDE.md#environment-and-dependencies) records the software environment. MATLAB `NaN` or an empty numeric CSV cell is a missing/not-applicable value and must not be silently replaced by zero. In source acquisitions an explicit nonnumeric cell stays an invalid observation in the row-level extraction. Decimal points are periods and numeric CSV delimiters are commas.

Read source files without modifying them. A changed model, parameter, input array or scientific code requires a new run and a new result identifier. Do not infer statistical independence from filename count, table-row count, root count, or timing repetition count. For execution commands, environment isolation and cache rules see `REPRODUCTION_GUIDE.md` and `README.md`.

## 7. Actual CSV schemas

The following inventories were generated from the delivered authoritative CSV headers. Each listing gives row count and the exact ordered field names; definitions and units are supplied above. This inventory does not replace the numerical validation records.

### `results/preload_analysis/archive_builds.csv` — 6 rows

`method`, `requested_boxes`, `actual_boxes`, `build_seconds`, `mass_relative_error`, `maximum_membership_violation`, `all_assigned`, `original_cycle_rows`, `payload_bytes`, `minimal_mass_support_bytes`, `schema`, `information_class`, `file_bytes`, `archive_key`

### `results/preload_analysis/query_results.csv` — 182 rows

`case_id`, `hotspot`, `beta_A`, `beta_B`, `boxes`, `direct_A`, `direct_B`, `difference`, `change_pct`, `separate_lower`, `separate_upper`, `standard_lower`, `standard_upper`, `shared_lower`, `shared_upper`, `sharp_lower`, `sharp_upper`, `separate_width`, `standard_width`, `shared_width`, `sharp_width`, `separate_resolved`, `standard_resolved`, `shared_resolved`, `sharp_resolved`, `interval_seconds`, `sharp_seconds`, `direct_seconds`, `k2_seconds`, `k2_difference`, `k2_error_nominal`, `violation_normalized`, `witness_violation`, `witness_passed`, `root_warning_boxes`, `valid_all`, `padding`

### `results/preload_analysis/timing_repetitions.csv` — 56 rows

`hotspot`, `repetition`, `method`, `seconds`

### `results/external_transfer/query_results.csv` — 24 rows

`group`, `boxes`, `J_A`, `J_B`, `difference`, `separate_lower`, `separate_upper`, `standard_lower`, `standard_upper`, `shared_lower`, `shared_upper`, `sharp_lower`, `sharp_upper`, `separate_width`, `standard_width`, `shared_width`, `sharp_width`, `separate_resolved`, `standard_resolved`, `shared_resolved`, `sharp_resolved`, `wrong_sign`, `violation_normalized`, `witness_violation`, `witness_count`, `interval_seconds`, `sharp_seconds`, `root_warning_boxes`, `passed`

### `results/external_transfer/sensitivity.csv` — 12 rows

`group`, `sample_A`, `sample_B`, `common_max_mm`, `J_A_33_129`, `J_B_33_129`, `difference_33_129`, `difference_65_129`, `difference_33_257`, `knots_change_normalized`, `measure_change_normalized`, `knots_sign_agrees`, `measure_sign_agrees`

### `results/ideal_joint/analytic_range_checks.csv` — 3 rows

`preload_kN`, `direct_damage`, `max_range_MPa`, `max_analytic_range_relative_error`, `analytic_range_passed`, `unseparated_cycle_count`, `separated_cycle_count`, `crossing_cycle_count`

### `results/ideal_joint/archive_builds.csv` — 2 rows

`method`, `requested_boxes`, `actual_boxes`, `build_seconds`, `mass_relative_error`, `maximum_membership_violation`, `all_assigned`, `original_cycle_rows`, `payload_bytes`, `minimal_mass_support_bytes`, `schema`, `information_class`, `serialized_bytes`

### `results/ideal_joint/mechanical_continuity.csv` — 3 rows

`preload_kN`, `separation_kN`, `continuity_relative_residual`, `continuity_passed`

### `results/ideal_joint/query_results.csv` — 4 rows

`domain`, `boxes`, `requested_boxes`, `preload_A_kN`, `preload_B_kN`, `direct_A`, `direct_B`, `difference`, `change_pct`, `separate_lower`, `separate_upper`, `standard_lower`, `standard_upper`, `shared_lower`, `shared_upper`, `sharp_lower`, `sharp_upper`, `separate_width`, `standard_width`, `shared_width`, `sharp_width`, `separate_resolved`, `standard_resolved`, `shared_resolved`, `sharp_resolved`, `aggregate_violation`, `local_witness_violation`, `witness_points`, `valid_all`, `root_warning_boxes`, `interval_seconds_descriptive`, `sharp_seconds_descriptive`, `direct_seconds_descriptive`

### `results/ideal_joint/response_curves.csv` — 9 rows

`preload_kN`, `separation_kN`, `load_kN`, `bolt_force_kN`, `stress_MPa`

### `results/ideal_joint/zero_change_controls.csv` — 2 rows

`domain`, `boxes`, `requested_boxes`, `preload_A_kN`, `preload_B_kN`, `direct_A`, `direct_B`, `difference`, `change_pct`, `separate_lower`, `separate_upper`, `standard_lower`, `standard_upper`, `shared_lower`, `shared_upper`, `sharp_lower`, `sharp_upper`, `separate_width`, `standard_width`, `shared_width`, `sharp_width`, `separate_resolved`, `standard_resolved`, `shared_resolved`, `sharp_resolved`, `aggregate_violation`, `local_witness_violation`, `witness_points`, `valid_all`, `root_warning_boxes`, `interval_seconds_descriptive`, `sharp_seconds_descriptive`, `direct_seconds_descriptive`, `direct_zero_exact`, `raw_sharp_zero_exact`

### `results/damage_attribution/response_diagnostics.csv` — 12 rows

`hotspot`, `beta`, `damage`, `reference_damage`, `change_pct`, `positive_contribution`, `negative_contribution`, `weighted_mass_positive_change`, `weighted_mass_negative_change`, `damage_from_ranges_above_knee`, `max_range_MPa`

### `results/damage_attribution/threshold_decisions.csv` — 2,184 rows

`case_id`, `method`, `threshold_pct`, `lower_delta_minus_threshold_DB`, `upper_delta_minus_threshold_DB`, `direct_target`, `resolved`, `wrong_sign`, `normalized_violation`

### `results/threshold_decisions/threshold_comparison.csv` — 4,368 rows

`case_id`, `hotspot`, `beta_A`, `beta_B`, `boxes`, `threshold_pct`, `method`, `construction`, `lower`, `upper`, `width_over_DB`, `direct_target`, `resolved`, `wrong_sign`, `normalized_violation`, `B_lower_from_archive`, `relative_denominator_positive`, `local_sharp_violation`, `sharp_nesting_violation`, `direct_sharp_seconds`, `zero_threshold_reused_current_formal`

### `results/slope_allocation/interval_attribution.csv` — 360 rows

`hotspot`, `beta_A`, `beta_B`, `interval`, `load_lo_kNm`, `load_hi_kNm`, `slope_A_MPa_per_kNm`, `slope_B_MPa_per_kNm`, `slope_difference_MPa_per_kNm`, `sensitivity_K_kNm_per_MPa`, `damage_contribution`, `contribution_pct_DB`, `cumulative_change_pct`

### `results/slope_allocation/mechanism_summary.csv` — 12 rows

`hotspot`, `beta_A`, `beta_B`, `damage_A`, `damage_B`, `direct_difference`, `change_pct`, `slope_attribution`, `reconstruction_normalized_error`, `secant_normalized_error`, `range_identity_max_normalized_error`, `offset_128MPa_relative_error`, `all_domain_weak_increase`, `all_domain_weak_decrease`, `positive_slope_intervals`, `negative_slope_intervals`, `positive_cycle_contribution`, `negative_cycle_contribution`, `positive_interval_contribution`, `negative_interval_contribution`, `passed`

### `results/slope_allocation/response_differences.csv` — 372 rows

`hotspot`, `beta_A`, `load_kNm`, `oriented_A_MPa`, `oriented_B_MPa`, `difference_MPa`, `centred_difference_MPa`


## 8. Upstream sources and derived provenance

`data/source_originals/` contains 342 original multichannel histories from integrated load simulations with unchanged numerical records, three occurrence-weight sources, the FE workbook used for all twelve PRELOAD maps and a cell export of the six MY construction curves. The two workbooks retain their numerical entries. File references identify source names without workstation directories. Each history's first header line identifies it by its filename. All remaining bytes and the original directory structure are preserved. The beta = 1 curve from this workbook is the nominal state. The five design load cases contribute 162 histories for DLC 1.2, 120 for DLC 2.4, 3 for DLC 3.1, 3 for DLC 4.1 and 54 for DLC 6.4. These counts follow the individual files and case register. The 64 histories listed for DLC 6.4 in the earlier study (doi:10.1016/j.tws.2024.112051, Table 1) differ from the 54 present in the project records. All 342 available histories enter the analysis. Full-file SHA-256 identities of the supplied files are in `data/source_originals/source_manifest.csv`.

Each history contains four header lines followed by 55 numeric columns: time in s and six channels at each of nine elevations. The archived channel order is `[Mx, My, Mz, Fx, Fy, Fz]`; moment/force conversion is 0.001 from N m/N to kN m/kN. The time increment is 0.05 s. The derived registry preserves case IDs, DLC, yaw, wind speed, seed, duration, row count and separate occurrence-weight fields. The current primary measure uses the MY channel at 11.5 m and normalized `weight_total`; a distinct 11.7 m transfer calculation interpolates the synchronized 11.5/23 m histories before rainflow counting.

`data/derived_provenance/` contains the derived case registry, PRELOAD-only point exports, exact workbook cell map and `source_to_derived_map.csv`. The original workbook source load is in kN and is multiplied by 168.3 m to obtain kN m. Raw stress ordinates are in MPa; response orientation and stress scaling are separate loader operations. The finite-element workbook supplies twelve response curves and 372 response points.


## 9. Height-sensitivity computation for Fig. S4 / Table S8

`height_sensitivity/inputs/cycles115.bin` and `cycles117.bin` preserve the original unweighted, per-case rainflow endpoints, counts and one-based case IDs (181,009 by 4 and 180,627 by 4 little-endian float64 row-major arrays). Each row is `[lower_kNm, upper_kNm, count, case_id]`; occurrence weights are applied exactly once from the shared case register. `height_sensitivity/recompute_height.py` evaluates the twelve active PRELOAD responses at both heights and reconstructs the figure and table values. `recount_height_cycles.m` reads the delivered simulation histories, interpolates synchronized MY before counting, and reconstructs both arrays. The two retained cycle arrays derive from all 342 simulated load histories.

## 10. Dependence between response scales

`results/scale_dependence/scale_dependence.csv` contains 240 rows, one per pair and amplitude for the full weighted cycle record. The thirty within-hotspot pairs share the same loading. Their identifiers follow Table S12. Column `epsilon` is the dimensionless relative half-width of each scale interval. Each `beta_A` is smaller than `beta_B`. Damage changes in all fields ending in `_pct` are percentages of the unscaled higher-preload damage at the same hotspot.

`nominal_pct` gives the unscaled difference (A minus B) as a percentage of the unscaled damage at B. The same denominator applies at every scale. The columns beginning with `common_` use a single scale across both responses. The `free_` columns allow the two factors to take any values in their respective intervals. The `min_pct` and `max_pct` suffixes denote bounds. `scale_at_min` and `scale_at_max` identify the common multipliers at the endpoints of the contrast interval. Each `resolved` flag counts a strict sign with the stated numerical margin. All calculated endpoints are farther from zero than the margin. The supplementary table counts flags by amplitude and reports the common count minus the separate count. These counts do not represent independent structures or estimated probabilities.

## 11. Construction, weights and assignment uncertainty

- `data/source_originals/MY_construction_maps.csv` preserves six sets of 31 pairs of coordinates and signed stresses from the grouping workbook. Thrust loads in kN use the 168.3 m arm. Moments supplied in kN m enter directly. These six series serve only to select the 14,981 cells. The PRELOAD workbook provides the unit-preload comparisons at both welds.
- `results/source_groups/groups.bin` uses the same row order and seven columns as `data/original_geometry.bin`. The five rows of `group_sequence.csv` give each target relative gap, retained cell count and largest attained gap across the six construction maps. `representative_sensitivity.csv` has 48 rows, with `weighted` for the cycle centroid and `geometric` for a feasible geometric centre. `width_over_nominal` divides interval width by the full nominal damage.
- `results/source_groups/row_labels.bin` and each of the seven `results/weight_linked/*.bin` files contain 181,009 little-endian unsigned 32-bit integers. Entry i gives the one-based group index for row i in `original_cycles.bin`. The two files for 14,981 groups use identical indices.
- `data/derived_provenance/case_weight_alignment.csv` maps original and compact history names to one-based case IDs by row order. `weight_total` is the primary condition-average entry from NumberTotal. `weight_original` and `weight_xlsx_original` are the two seed assignments. `weight_original_group_mean` records the mean from the text assignment. Condition keys combine DLC, yaw in degrees, wind speed in m/s and duration in seconds. There are 56 six-seed conditions and six singletons. Each register is divided by its own total. In the permutation calculation the multiset within each condition is rescaled to its primary total, then rearranged among its seeds.
- `results/weight_assignment/weight_bounds.csv` has 270 rows, crossing 30 pairs with three thresholds and three scale half-widths (including zero). `lower` and `upper` are dimensionless damage contrasts after optimizing over weights and scales. Prefixes `primary`, `text` and `sheet` fix the assignment. `reference` gives unscaled primary damage at the higher preload. Each `*_change_pct` is the zero-threshold, unit-scale relative change under that column's own weights. Sign fields use +1, −1 and 0 for positive, negative and unresolved. `weight_margins.csv` brackets loss of the primary sign at zero threshold, after rearrangement. `lost_at_zero` means the sign is already unresolved at unit scale. `above_grid` denotes right censoring at a half-width of 0.001. `oriented_at_lo` and `oriented_at_hi` give the least contrast after multiplication by the primary sign.
- `results/weight_linked/linked_thresholds.csv` has 546 tasks and four assignments per task. Columns `direct_*` bound the threshold functional. Columns `combined_*` combine bounds on the contrast and reference within each fixed assignment. In the `permutation` rows, the same assignment acts on both terms before optimization. `reference_lower` bounds higher-preload damage from below. `scale` is primary full-record damage at A plus (1 + threshold_pct/100) times primary full-record damage at B. `minimum_normalized_endpoint` divides the smallest absolute bound by this scale.

## 12. Probability of losing a strict ordering

- `results/order_probability/order_probability.csv` contains 120 rows for the complete record (`builder=record`, `cells=0`) and 32 rows for grouped records (`geometry` or `decision`). `beta_high` and `beta_low` identify the higher and lower full-record damage at unit scale. They need not be in decreasing order of preload. Each scale lies in [1 − epsilon, 1 + epsilon]. The two marginals are both uniform or both symmetric triangular. A tie counts as loss. With grouped cycles, the event means that some common placement compatible with the supplied groups permits loss at that scale pair.
- `product_lower` and `product_upper` bracket the probability under independent scales. `supremum_lower` and `supremum_upper` bracket its maximum over all dependence structures with the stated marginals. All entries are fractions. Multiply by 100 for percentages. `intervals` gives the number of physical subdivisions per axis. Prefix `coarse_` uses half as many. Differences between percentages are expressed in percentage points.
- `order_frontiers.csv` contains 16 sets of 1,025 physical nodes for grouped records. The horizontal index `column` runs from 0 to 1,024 for the higher-damage scale. The vertical index follows the lower-damage scale. Each index j corresponds to 1 − epsilon + 2 epsilon j/1024. `inner_cut` and `outer_cut` give the first vertical indices at which the lower contrast endpoint is at most the negative and positive guard, respectively. Zero covers the whole vertical extent and 1,025 denotes an empty set. `code/order_strip_bounds.m` converts the adjacent cuts to inner and outer steps and then applies the marginal CDF.
- `frontier_extrema.csv` records 16 grouped calculations shared by both marginal laws. `queries` counts distinct scale pairs evaluated. `warn_boxes` counts cell diagnostics over queries, including repetitions. `near_nodes` counts evaluations inside the numerical guard. `normalized_guard`, `witness_discrepancy` and `inclusion_discrepancy` use the sum of unit-scale full-record damages as denominator. `min_corner`, `max_corner` and `center` are lower contrast endpoints in damage units.
- `results/margin_screen/margin_screen.csv` contains 60 full-record pairs and amplitudes. `critical_lower` and `critical_upper` bound the half-width of the first tie. `high_min` through `low_max` enclose the two damage derivatives with respect to scale. `switches_high` and `switches_low` count distinct internal knee crossings. `slope_deviation` bounds the absolute departure of the slope of the equality curve from one in physical coordinates. Fields ending in `floor` or `cap` are analytical lower or upper bounds in probability units.

## 13. Coupling bounds and fixed positions

- `results/coupling_limits/coupling_infimum.csv` has the same key fields as `order_probability.csv`. Its 152 rows give lower and upper numerical bounds on the infimum over all scale couplings for fixed marginals. A common multiplier realizes zero on the full record. For grouped cycles `coarse_` uses half the intervals per axis.
- `results/coupling_limits/onset_coefficients.csv` gives the first positive opposing scale amplitude for each of 30 full-record pairs. `normalized_residual` divides the absolute contrast at this tie by the sum of the two unscaled damages. `rows_crossing_knee` counts crossings in the initial bracket. `knee_clearance` is the minimum absolute difference of the range divided by the knee from one at the bracket ends. `derivative_high` and `derivative_low` are derivatives of damage with respect to each multiplier at the tie. The two intercepts refer to the unit physical scale square after division by the normalized excess amplitude. The last four columns are leading coefficients in Eq. (17), in probability units.
- `results/fixed_placement/placement.csv` gives one endpoint pair per label for each of eight fixed measures. `placement.bin` contains the last three fields in identical row order as 8,704 by 3 row-major little-endian float64 values, without a header. Use this array for exact comparisons with the stored coordinates. `lower_kNm` and `upper_kNm` are bending moments in kN m. `mass` is the dimensionless cell weight. Row membership and support bounds come from the corresponding archive in `results/preload_analysis`.
- `results/fixed_placement/fixed_order.csv` gives 32 probability comparisons on fixed admissible measures. `unit_contrast` is higher minus lower damage at unit multipliers, with states ranked by the full record. `witness_error` is the sum of mass-weighted absolute residuals divided by the two full unscaled damages added together. For each of `product`, `supremum` and `infimum` the lower and upper entries bracket the probability for the selected placement. Each `gap_cap` is the nonnegative part of the upper scale-dependent probability bound minus the lower probability bound for that placement. It bounds the increase over the supremum across all fixed compatible measures. Probability entries are fractions.

## 14. Fixed-placement decisions and scale sensitivity

The [decision tables](extensions/ranking_decisions/README.md) use the same 182 archive cases and 30 pairs as the threshold calculation. The signed radius t gives scales 1 − t at A and 1 + t at B. Each of the 910 rows of [corner_extrema.csv](extensions/ranking_decisions/results/corner_extrema.csv) gives the lower and upper damage difference at the **same** scale pair. Both endpoints include the empirical numerical allowance. For each of the two positive half-widths, [classification.csv](extensions/ranking_decisions/results/classification.csv) combines the opposite corners to distinguish a strict common order, a possible tie for every fixed placement and a result that depends on placement. The summary counts in [class_counts.csv](extensions/ranking_decisions/results/class_counts.csv) refer to the primary condition-average weights.

For the TC2-18 example only, [corner_bounds.csv](extensions/ranking_decisions/results/corner_bounds.csv) and [fixed_contrasts.csv](extensions/ranking_decisions/results/fixed_contrasts.csv) reverse the contrast to nominal minus half preload. The percentage denominator is the full-record nominal damage at unit scales. The [oscillation comparison](extensions/ranking_decisions/results/grouping_increment.csv) distinguishes a floor on the analytical bound from actual increases in probability in percentage points. The [two-cycle calculation](extensions/ranking_decisions/results/asymmetric_onset.csv) reports probabilities as fractions.

In [response_checks.csv](extensions/input_sensitivity/results/response_checks.csv), Table S16 uses `PCHIP` for direct shape-preserving cubic Hermite evaluation and `PWL61` for a piecewise-linear fit through the original knots and the interpolated midpoints. Both apply the same primary weights. The [signed increment contrasts](extensions/ranking_decisions/results/increment_contrasts.csv) use uncorrected MPa and take the half-preload value minus the nominal value.

## Figure data

[Panel index](figures/figure_data_index.csv) gives paths relative to this folder. Multiple files in `direct_inputs` are separated by a vertical bar. `native_source` identifies the editable figure. `routine` is the drawing or geometry entry within `plot_or_geometry_code`. The graphical abstract is denoted by GA.

`figures/data/Fig01_workflow_nodes.csv` maps concept numbers to panels and operations. The variable `node` is a workflow identifier. Geometric dimensions come from the CAD sources, not from this list.

`figures/data/FigS04_row_counts.csv` records the design load case (`dlc`), history count, unweighted row totals at 11.5 and 11.7 m, and `change` equal to the second count minus the first. The three fault subcases share the design case 2.4. Counts are distinct from the occurrence weights used for Miner damage.

`figures/data/FigS09_zero_contours.csv` contains nine ordered response-scale pairs per hotspot. `scale_A` multiplies the half-preload stress response and `scale_B` multiplies the nominal response. `change_A_pct` and `change_B_pct` are 100 times the respective departures from unity. `contrast_over_nominal` is half-preload damage minus nominal-preload damage after scaling, divided by unscaled nominal damage. The signed residual is dimensionless. Coordinates are solutions of a deterministic equality.

`figures/data/Fig11_interval_contribution_data.csv` contains 30 successive intervals for each of 12 hotspot and preload combinations. Panels (a,b) retain intervals 11 through 21, including the zero-valued intervals on either side of the nine contributing intervals. Panels (c,d) use cumulative sums from the lowest moment. Moment ordinates in kN m are divided by 1,000 for MN m or 10³ kN m.


Fig. 12 uses `results/order_probability/order_frontiers.csv` and `order_probability.csv` in that folder. Fig. S10 uses `results/weight_assignment`, `results/weight_linked` and `extensions/scale_robustness/results/scale_sensitivity/scale_margins.csv`. Sources for the drawings and the graphical abstract are listed by panel in `figures/figure_data_index.csv`.

## Sensitivity and reference calculations

The [publication table map](data/publication_tables/table_display_map.csv) also points to the CSV files for Tables 5, 6 and S15–S19. The [input sensitivity notes](extensions/input_sensitivity/README.md) give the units and denominators for the history, stress and probability checks. The [earlier-study comparison](extensions/legacy_comparison/README.md) gives the definitions used for the lifetime ratios and the alternative fits. The [nodal perturbation notes](extensions/ordinate_bounds/README.md) define the error radius in uncorrected MPa and the coordinates of explicit witnesses.

## Joint calibration sensitivity

The [joint calculation](extensions/ordinate_bounds/README.md) defines the 150 rows in [joint_radii.csv](extensions/ordinate_bounds/results/joint_radii.csv). The amplitude is in percent of unit scale and both error bounds are in MPa before stress correction. The normalized gap uses the larger unperturbed damage as denominator.

## Values in Tables S15 and S17

For Table S15, the earlier values are the stored totals in cells B2:C7 of the worksheet 变化曲线. The present values are the damage115_A column in Table_S8_height_sensitivity.csv multiplied by 1,000,000. The two columns of relative changes in preload_comparison.csv use the corresponding nominal values as denominators.

For Table S17, select rows with pair_S12 equal to 11, 26, 21 and 8, in that order, from extensions/input_sensitivity/results/response_checks.csv. Compare change_pct for PWL31_Mean with full_cycles_only. Section S9.3 uses rainflow_summary.csv for the number of residual cycles and the agreement between the two counting routes. Its two nominal half-cycle shares are nominal_halfcycle_share_pct for the Mean rows in weight_checks.csv.

## Load and calibration diagnostics

The [load-coordinate table](extensions/load_coordinates/README.md) records changes in moment (kN m) and shear (kN) by window length. [Condition weights](extensions/condition_weights/README.md) distinguish relative occurrence counts, normalized mixture shares and directed contrasts as percentages of nominal damage for each allocation. [Calibration tables](extensions/calibration_study/README.md) give signed stresses and error radii before correction (MPa), first-tie amplitudes and loss probabilities (%). An interval for a critical radius brackets a deterministic threshold. It carries no probability level.
