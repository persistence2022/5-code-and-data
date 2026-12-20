# Scientific sources for the PowerPoint drawings

## Structural geometry

The tower and space KK connection use hidden-line projections of the three-dimensional AutoCAD drawings in [model_geometry/native](model_geometry/native/). The [geometry source map](model_geometry/source_map.json) identifies the selected solids, view directions and drawing provenance. Each projection has its own display scale. TC1 and TC2 denote the upper and lower column members, respectively. The weld-toe responses correspond to TC1-18 and TC2-18. The callouts identify members rather than precise weld coordinates.

## Figure 1

Sections 2–4 and 7 of the article and Sections S1–S4 and S6–S8 of the Supplementary Information define the inputs, algorithms and comparisons. The cycle bars, cell partitions, boundary candidates, interval decisions and verification icons illustrate these definitions. At matched budgets the response-informed builder takes six PRELOAD calibration maps. The geometric builder uses only the weighted endpoints. A separate 14,981-cell partition uses six MY construction curves. The boundary calculation uses the supports, masses and paired kernel. The exact interval allocation also uses the original weighted cycles.

In the diagrams, 1 MN m equals 1,000 kN m. The two TC1-18 response curves and the signed interval contributions compare half and nominal bolt preload under the same loading measure. [Figure 1 inputs](figure_1/source/scientific_data.json) select the values from the response and contribution tables for Fig. 9. Positive and negative bars report contributions relative to the nominal damage. The static response uses the 168.3 m moment arm in Section 2.1.

Section 7.6 and Fig. 12a give the scale calculation in panel (d). The horizontal coordinate is the nominal rank and the vertical coordinate is the half-preload rank. The cyclic shift uses the lower probability bound for the 128-cell response-informed grouping of TC2-18. The shaded corner is the triangle above the unwrapped segment of the shifted coupling within the loss region. Its area bounds the independent probability from below.

The other checks in panel (d) use the [stress-domain rainflow counts](../extensions/input_sensitivity/results/rainflow_summary.csv), the [three history-weight assignments](../extensions/input_sensitivity/results/weight_checks.csv) and the [nodal error bounds](../extensions/ordinate_bounds/results/radii.csv). For half versus nominal preload the two horizontal intervals bracket the smallest uniform error limit permitting a tie on the full record. The endpoints use unscaled stress errors in MPa and are labelled with outward rounding, as in Table 6.

## Graphical abstract

The boundary sketch illustrates ordered moment endpoints, response knots, fatigue knees and extremum candidates. The calculation assumes a common loading measure, consistently oriented monotone piecewise-linear responses and the range-based FAT90/Miner law with powers three and five. The displayed identity gives the slope allocation in Section 7.2.

The decision counts in Fig. 8 and Section S7.3 use the [threshold records](../results/threshold_decisions/threshold_comparison.csv) and their [figure data](../figures/data/Fig08_threshold_comparison.csv). For the sharp method on the same supports and masses, the direct threshold bounds resolve 384 comparisons and the combined marginal bounds resolve 321. The 546 tasks comprise 182 related cases evaluated at relative thresholds of −0.5%, zero and +0.5%.

The response curve and interval charts use the [response ordinates](../figures/data/Fig09_response_differences.csv), [signed contributions](../figures/data/Fig09_interval_attribution.csv) and [damage summary](../figures/data/Fig09_attribution_summary.csv) of Fig. 9. The TC1-18 response plot compares half and nominal preload. The two contribution plots share a symmetric vertical scale and span −168,300 to 201,960 kN m. All intervals outside that window contribute zero under the prescribed loading. The sums relative to nominal damage are +0.6877% at TC1-18 and −0.7285% at TC2-18. The [graphical abstract inputs](graphical_abstract/source/scientific_data.json) include the full coordinates for both hotspots. Each input file lists its tabular sources relative to its own directory.

[Order probabilities](../results/order_probability/order_probability.csv) supply the TC2-18 comparison in the last row. The same weights act on the same cycles for each preload. Each response has a uniform scale from 0.999 to 1.001. For a compressed record, loss means at least one compatible placement admits a tie or reversal. For the complete record, it means the fixed cycles give a tie or reversal. Each maximum is taken over joint laws with those marginals. Markers and columns are midpoints of discretization brackets. See Section 7.6 and Table S14.

## Figure S9

Section S8.5 and Table S13 compare factors that move together with factors that vary separately. The TC1-18 and TC2-18 scale domains use the same 181,009 rows as the main study. The plots compare half with nominal preload. The [equal-damage coordinates](../figures/data/FigS09_zero_contours.csv) delimit the sign regions within ±0.1000% in each response factor. The full domains and corner enlargements use the same coordinates. The endpoints of the [scale-dependent contrasts](../results/scale_dependence/scale_dependence.csv) give the sign checks.
