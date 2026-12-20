# Independent boundary-extremum reference

This check covers 96 designed mathematical cases and 24 flagged archive cases. Each JSON record contains two monotone piecewise-linear response maps, their nonnegative query factors, one seven-column support record and the corresponding stored MATLAB extrema. The independent implementation reconstructs response-knot and fatigue-knee partitions from affine half-plane intersections, enumerates full third/fifth-power edge polynomials and uses NumPy polynomial roots. It does not use the production solver's positive-root degree reduction.

The numerical criterion is the maximum difference in the two extrema divided by the sum of the largest factor-weighted component damages on the support, with a smallest-positive-normal floor. The fixed acceptance threshold is 10^-10. This is an ordinary-double implementation check on supplied cases.

Requirements: Python 3.12.14 and NumPy 2.3.5 were used for the supplied reference execution. NumPy is the only third-party dependency. No random generator, external service or private file is required.

Run from this directory, choosing an output directory that does not exist:

```text
python verify_boundary_cases.py --output boundary_check
```

The script writes all 120 case results and a summary containing runtime versions, input/code SHA256 values and the acceptance result. It reads the case JSON and does not write to it. The supplied reference run has zero failures and maximum normalized discrepancy 8.76079784186968e-16.

The MATLAB bounds are retained reference values. The command above independently recalculates mathematical extrema in Python; it does not execute MATLAB. To evaluate a fixture with the delivered MATLAB solver, pass its `A`, `B` and row-vector `G` to `sharp_box_bounds(A,B,G)` after adding the package `code` directory to the MATLAB path. The enclosing article's Supplementary Section S2 gives the scientific assumptions and numerical conventions.
