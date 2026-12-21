# When do grouped rainflow cycles preserve fatigue damage rankings under uncertain stress calibration?

The inputs comprise 342 aeroelastic load histories for one lattice wind turbine support, static response curves, monotonic connection tests and an analytical joint model. The calculations compare damage under shared loading. They also quantify the probability that response scaling and the retained cycle information permit a tie or reversal.

## Getting started

1. Clone the [repository](https://github.com/persistence2022/5-code-and-data) or extract the complete package to a short, writable path. Use the directory containing this README and the `code`, `data` and `results` folders as the working directory. Keep the original Unicode filenames and line endings. Verify the files with `python -B scripts/verify_distribution.py` before starting MATLAB.
2. Use MATLAB R2024b (64-bit Windows) with the supplied `code` directory. Signal Processing Toolbox supplies `rainflow` for time-history reconstruction. The positive rule uses `lsqnonneg`. The [environment notes](REPRODUCTION_GUIDE.md#environment-and-dependencies) distinguish the numerical, probability and graphics dependencies. Use the [reproduction guide](REPRODUCTION_GUIDE.md) for the full sequence, software dependencies and independent checks.
3. Run the following small tests in a working copy with unused output names.

```matlab
addpath(fullfile(pwd,'code'))
run_analysis('modules','module_test')
run_analysis('smoke','archive_test')
run_analysis('order_probability','cut_test','fixture')
```

The [data dictionary](data_dictionary.md) defines the columns, units, populations and denominators. [Source-to-result map](data/derived_provenance/source_to_derived_map.csv) identifies upstream records. The [panel index](figures/figure_data_index.csv) connects 91 numbered panels and five parts of the graphical abstract to their inputs and drawing routines.

## Result sets

| Folder | Calculation |
|---|---|
| `results/preload_analysis` | 180 matched-budget cases and two comparisons on 14,981 cells |
| `results/source_groups` | Source grouping, cycle membership and sensitivity to representative points |
| `results/threshold_decisions` | 546 threshold tasks, four methods and two formulations |
| `results/damage_attribution` and `results/slope_allocation` | Cycle sums and exact contributions from 30 moment intervals for 12 weld and preload combinations |
| `results/weight_assignment` | Full-cycle thresholds and scale margins under within-condition assignments |
| `results/weight_linked` | Fixed-group threshold intervals for four weight specifications |
| `results/order_probability` | Loss of a strict ordering under independent scales and its maximum over couplings |
| `results/coupling_limits` | Infima under fixed marginals and coefficients at the first tie |
| `results/fixed_placement` | Eight admissible sets of fixed cycle positions and 32 probability comparisons |
| `results/margin_screen` | Derivative bounds and probability intervals from the first tie |
| `extensions/scale_robustness/results` and `results/scale_dependence` | Scale margins and matched common and separate factors |
| `results/joint_uncertainty` | Joint effects of cycle grouping and separate scales |
| `results/external_transfer` | Synthetic endpoint pairs evaluated on measured monotonic responses |
| `results/ideal_joint` | Elastic joint with unilateral separation |
| `extensions/future_response/results` | Prescribed response changes, repeated timings and root diagnostics |
| `extensions/independent_extrema/runs` | Bernstein enclosures on the entire feasible domain |
| `verification/boundary_extrema` and `results/independent_slope_gauss` | Independent polynomial extrema and knee-split quadrature |
| `k2_rebuild` and `height_sensitivity` | Positive quadrature and rainflow reconstruction at two elevations |

## Publication figures

Run the following in MATLAB on Windows with Times New Roman installed. Use a new output directory.

```matlab
addpath(fullfile(pwd,'code'))
export_delivered_figures(fullfile(pwd,'publication_graphics'))
```

The entry draws 20 quantitative figures (Figs. 2–12, S1–S8 and S10). It computes the 18 coordinates for Fig. S9 from the cycle records and checks the PowerPoint drawings and vector exports for Fig. 1, Fig. S9 and the graphical abstract. See [artwork sources](artwork_sources/README.md) and [scientific inputs](artwork_sources/SCIENTIFIC_SOURCES.md). Editable files are in `figures/native` and `artwork_sources`. Fig. S9 uses pywin32 to draw the four panels in PowerPoint. The SVG converter uses lxml and PyMuPDF. See the [drawing instructions](artwork_sources/response_scaling/README.md). The published layouts use the supplied analytical results and timing repetitions. The MATLAB runs also generate diagnostic plots for individual analyses.

The quantitative PDFs in `figures/publication` include embedded fonts. To embed fonts in regenerated files with an installed Adobe Illustrator application, run the command below in PowerShell.

```powershell
.\code\embed_publication_pdf_fonts.ps1 -InputDirectory '.\publication_graphics' -OutputDirectory '.\publication_graphics_embedded'
```

The SVGs for Word preserve glyphs as paths. Use the native FIG and PPTX files to edit the text. To regenerate these paths from the vector PDFs, use fresh output directories.

```text
python -B code/outline_publication_svg.py --input figures/publication --output outlined_figures
python -B code/outline_publication_svg.py --input artwork_sources/graphical_abstract --output outlined_abstract
```

## Data sources

The integrated aeroelastic simulations modelled a 5.5 MW turbine and an equivalent tubular representation of its lattice tower. The load simulations and static finite-element responses are described in [Engineering Structures](https://doi.org/10.1016/j.engstruct.2023.117314) and [Thin-Walled Structures](https://doi.org/10.1016/j.tws.2024.112051). Each preload comparison uses the nominal state from its own preload series. A separate set of six curves determines the 14,981-cell partition.

The [external specimen data](data/external/README_sources.md) are by Manuela Cabrera Duran, Walid Tizani and Jelena Ninic, Mendeley Data, [10.17632/z9d3hw9szy.1](https://doi.org/10.17632/z9d3hw9szy.1). Their [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) attribution accompanies the 28 source files and their derived data.

## Sensitivity and reference calculations

* [Archive decisions and calibration](extensions/ranking_decisions/README.md) classifies 182 archive comparisons at two scale half-widths. It also reproduces the two-threshold criterion, the fixed placements at TC2-18, the grouping estimate, the effect of interpolation and the two-cycle example with unequal damage derivatives.
* [Threshold decisions and stress transfer](extensions/decision_evidence/README.md) separates zero and nonzero thresholds, relates hub forces to signed stress increments and reports row-specific probability bounds.

* [Independent counting and sensitivity calculations](extensions/input_sensitivity/README.md) reproduce the comparisons of input choices, conditional probabilities, paired outcomes and local asymptotic behaviour in Section S9.
* [Nodal stress bounds](extensions/ordinate_bounds/README.md) give a sufficient radius for preserving the damage ranking and perturbed curves that reach or cross a tie for each of the 30 pairs in Section 7.8.
* [Comparison with the earlier study](extensions/legacy_comparison/README.md) distinguishes the published lifetime ratios from scenarios recomputed here. The historical algorithms and the original finite-element solvers are outside the scope of this archive.

See [stress calibration](extensions/ordinate_bounds/README.md) for the full-record bounds with simultaneous changes in response scales and nodal stresses at both welds.

## Load coordinates, occurrence weights and calibration

* [Station loads](extensions/load_coordinates/README.md) links the six start-up and shutdown records to the moment and shear changes in Section S5.1.
* [Occurrence weights](extensions/condition_weights/README.md) reports the 62 condition totals and the effect of redistributing power production weight across 27 wind-speed and yaw combinations in Sections 7.7 and S9.4.
* [Stress calibration](extensions/calibration_study/README.md) gives the constrained error radii in Table 7, perturbations at 800 kN, the equal-correlation example and the signed-response calculations in Sections 2 and 7.
