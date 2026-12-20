# Independent global extrema design

The campaign includes 44 cases: analytic controls, nearly cancelling kernels, repeated stationary roots, generated piecewise-linear responses and cells from the loading archive. Full-domain simplicial subdivision uses degree-five Bernstein polynomial enclosures. The normalized gap tolerance is 1e-10, with limits of 40000 splits and 20 seconds per case. A 2048-epsilon roundoff allowance is used with ordinary double arithmetic.

Eight nondegenerate archive-cell comparisons and fourteen representative root-warning cases are separate diagnostic sets. The 44-case construction is deterministic and does not read solver outcomes. Root-warning selection follows the response-update campaign. The mathematical definitions and actual results are reported in Supplementary Information, Section S8.2. Execution commands and output dependencies are given in the package `REPRODUCTION_GUIDE.md`.
