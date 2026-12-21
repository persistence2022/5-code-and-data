import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.io import loadmat
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from check_order_probabilities import edges, edge_min, maps, phi

RESULTS = ROOT / "results"
RADII = (0., .0005, .001)
LEVELS = (-.5, 0., .5)
MARGIN = 1e-10


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(folder, name, rows):
    with (folder / name).open("x", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def direction(lo, hi):
    if not (math.isfinite(lo) and math.isfinite(hi) and lo <= hi):
        raise ValueError((lo, hi))
    return int(lo > 0) - int(hi < 0)


def threshold_data():
    signs = defaultdict(dict)
    for r in read(RESULTS / "threshold_decisions/threshold_comparison.csv"):
        if r["method"] != "sharp":
            continue
        method = {"direct_functional": "direct", "separate_combination": "combined"}[r["construction"]]
        key = r["case_id"], "average", method
        t = float(r["threshold_pct"])
        lower, upper = float(r["lower"]), float(r["upper"])
        decision = direction(lower, upper)
        assert t not in signs[key] and lower <= float(r["direct_target"]) <= upper
        assert float(r["B_lower_from_archive"]) > 0 and abs(decision) == int(r["resolved"])
        signs[key][t] = decision
    assert len(signs) == 364
    for r in read(RESULTS / "weight_linked/linked_thresholds.csv"):
        assert float(r["reference_lower"]) > 0
        for method in ("direct", "combined"):
            key = r["case_id"], r["assignment"], method
            t = float(r["threshold_pct"])
            decision = direction(float(r[method + "_lower"]), float(r[method + "_upper"]))
            assert decision == int(r[method + "_sign"])
            if r["assignment"] == "average":
                assert signs[key][t] == decision
            else:
                assert t not in signs[key]
                signs[key][t] = decision
    assert len(signs) == 182 * 4 * 2 and all(set(a) == set(LEVELS) for a in signs.values())
    return signs


def passes(test):
    return int(test[-.5] == 1 and test[.5] == -1)


def screen_counts(signs, keys):
    out = []
    for assignment in ("average", "text", "workbook", "permutation"):
        for method in ("direct", "combined"):
            tests = {k: signs[k, assignment, method] for k in keys}
            selected = {k for k, t in tests.items() if passes(t)}
            subset = {k for k in selected if tests[k][0] != 0}
            out.append(dict(assignment=assignment, method=method, cases=len(tests),
                            pass_both=len(selected), pass_and_rank=len(subset),
                            pairs=len(set(keys.values())),
                            pairs_pass_any=len({keys[k] for k in selected}),
                            pairs_pass_and_rank_any=len({keys[k] for k in subset})))
    return out


def corner_interval(grid, forward, reverse, maxima, t):
    x, y = 1 - t, 1 + t
    w = grid[:, 4]
    cap = w @ (phi(maxima[0] * x) + phi(maxima[1] * y))
    pad = 64 * np.finfo(float).eps * (len(w) + 100) * cap
    lo = edge_min(forward, x, y, w)
    hi = -edge_min(reverse, y, x, w)
    return lo - pad, hi + pad, pad


def extrema(cases, signs, reference):
    keys, bounds, classes, examples = {}, [], [], []
    relative_error, gap, unit_error = [], [], []
    if reference:
        external = {(r["case_id"], float(r["signed_radius"])): r for r in read(reference)}
        assert len(external) == len(cases) * 5
    for row in cases:
        key, spot = row["case_id"], row["hotspot"]
        a, b = float(row["beta_A"]), float(row["beta_B"])
        assert key not in keys and a < b
        keys[key] = (spot, a, b)
        da, db = float(row["direct_A"]), float(row["direct_B"])
        total = da + db
        path = RESULTS / "preload_analysis" / f"case_{key}.mat"
        grid = loadmat(path, variable_names=["G"])["G"]
        assert len(grid) == int(row["boxes"]) and np.all(grid[:, 4] >= 0)
        first, second = maps[spot, a], maps[spot, b]
        fwd = edges(grid, first, second)
        rev = fwd[0], fwd[3], fwd[4], fwd[1], fwd[2]
        maxima = [np.interp(grid[:, 3], *c) - np.interp(grid[:, 0], *c) for c in (first, second)]
        corners = {}
        for t in (0., .0005, -.0005, .001, -.001):
            lo, hi, pad = corner_interval(grid, fwd, rev, maxima, t)
            direction(lo, hi)
            corners[t] = lo, hi, pad
            bounds.append(dict(case_id=key, signed_radius=t, padding=pad, lower=lo, upper=hi))
            if t == 0:
                delta = max(abs(lo - float(row["sharp_lower"])), abs(hi - float(row["sharp_upper"])))
                unit_error.append(delta / total)
            else:
                gap.append(min(abs(lo), abs(hi)) / total)
            if reference:
                other = external.pop((key, t))
                for field, value in (("lower", lo), ("upper", hi)):
                    ref = float(other[field])
                    relative_error.append(abs(value - ref) / total)
                    assert np.sign(value) == np.sign(ref)
        direct, combined = (signs[key, "average", m] for m in ("direct", "combined"))
        unit = direction(*corners[0][:2])
        assert unit == direct[0] == combined[0]
        assert not passes(combined) or passes(direct)
        for e in RADII[1:]:
            l_min, u_min, _ = corners[e]
            l_max, u_max, _ = corners[-e]
            assert l_min <= corners[0][0] <= l_max and u_min <= corners[0][1] <= u_max
            if l_min > 0 or u_max < 0:
                label = "strict"
                assert unit != 0
            elif u_min <= 0 <= l_max:
                label = "universal_tie"
            else:
                label = "mixed"
            rho3 = ((1 + e) / (1 - e)) ** 3
            if rho3 > max(1.005, 1 / .995) and passes(direct):
                assert label == "universal_tie"
            classes.append(dict(case_id=key, hotspot=spot, beta_A=a, beta_B=b, epsilon=e,
                                unit_sign=unit, direct_band=passes(direct), combined_band=passes(combined),
                                ratio_factor=rho3, classification=label))
        if spot == "TC2-18" and (a, b) == (.5, 1.) and key.startswith("decision_") and len(grid) in (128, 2048):
            for e in RADII:
                lo, hi, pad = corners[-e]
                examples.append(dict(cells=len(grid), epsilon=e, nominal_scale=1-e, half_scale=1+e,
                                     reference=db, lower_raw_pct=100*(-hi+pad)/db,
                                     upper_raw_pct=100*(-lo-pad)/db, padding_pct=100*pad/db,
                                     lower_pct=-100*hi/db, upper_pct=-100*lo/db))
    assert len(keys) == 182 and len(examples) == 6 and min(gap) > MARGIN and max(unit_error) <= MARGIN
    print("Smallest normalized nonzero-amplitude endpoint distance", min(gap))
    print("Largest normalized unit-scale difference", max(unit_error))
    if reference:
        assert not external and max(relative_error) <= MARGIN
        print("Largest normalized endpoint difference across both implementations", max(relative_error))
    counts = []
    for e in RADII[1:]:
        for population in ("all", "unit_resolved"):
            sample = [r for r in classes if r["epsilon"] == e and (population == "all" or r["unit_sign"])]
            for label in ("strict", "universal_tie", "mixed"):
                subset = [r for r in sample if r["classification"] == label]
                counts.append(dict(epsilon=e, population=population, cases=len(sample), classification=label,
                                   count=len(subset), pairs_any=len({keys[r["case_id"]] for r in subset}),
                                   direct_band=sum(r["direct_band"] for r in subset),
                                   combined_band=sum(r["combined_band"] for r in subset)))
    return {"paired_thresholds.csv": screen_counts(signs, keys), "corner_extrema.csv": bounds,
            "classification.csv": classes, "class_counts.csv": counts, "corner_bounds.csv": examples}


def inputs():
    source = json.loads((ROOT / "data/source_metadata.json").read_text(encoding="utf-8-sig"))
    curves = {}
    for idx in source["pre"]:
        item = source["curves"][idx - 1]
        key = item["hotspot"], float(item["preload"])
        curves[key] = np.array(item["x"]), np.array(item["y"]), float(item["stressFactor"])
    u, v, w = np.fromfile(ROOT / "data/original_cycles.bin", dtype="<f8").reshape(-1, 3).T
    assert len(u) == 181009 and np.all(u <= v) and np.min(w) >= 0
    for x, y, factor in curves.values():
        assert len(x) == 31 and np.all(np.diff(x) > 0) and np.all(np.diff(y) <= 0) and factor > 0
        assert x[0] <= u.min() <= v.max() <= x[-1]
    return curves, u, v, w


def stress_range(curve, u, v, mode="PWL31"):
    x, y, factor = curve
    if mode == "PWL31":
        span = np.interp(u, x, y) - np.interp(v, x, y)
    elif mode == "PCHIP":
        interpolant = PchipInterpolator(x, y, extrapolate=False)
        span = interpolant(u) - interpolant(v)
    elif mode == "cubic_LS":
        fit = np.polynomial.Polynomial.fit(x, y, 3)
        span = fit(u) - fit(v)
    else:
        raise ValueError(mode)
    assert np.all(span >= 0)
    return span * factor


def damage(span, mass, scale=1.):
    r = scale * span
    knee = 90. / np.cbrt(5.)
    individual = np.where(r >= knee, (r / 90.)**3 / 2e6, (r / knee)**5 / 1e7)
    return math.fsum(individual * mass)


def interpolation(curves, u, v, w):
    rows, residuals, increments = [], [], []
    base = read(ROOT / "extensions/input_sensitivity/results/response_checks.csv")
    pairs = [r for r in base if r["scenario"] == "PWL31_Mean"]
    reported = {(r["scenario"], int(r["pair_S12"])): r for r in base}
    assert len(pairs) == 30
    baseline = {}
    for mode in ("PWL31", "PCHIP", "cubic_LS"):
        totals = {key: damage(stress_range(curve, u, v, mode), w) for key, curve in curves.items()}
        for row in pairs:
            h, idx = row["hotspot"], int(row["pair_S12"])
            a, b = float(row["beta_A"]), float(row["beta_B"])
            da, db = totals[h, a], totals[h, b]
            change = 100 * (da / db - 1)
            expected = reported["PWL31_Mean" if mode == "PWL31" else mode, idx]
            assert abs(change - float(expected["change_pct"])) < 1e-9
            if mode == "PWL31":
                baseline[idx] = change
            shifts = [t for t in LEVELS if np.sign(change - t) != np.sign(baseline[idx] - t)]
            assert shifts == [float(q) for q in expected["shifted_thresholds_pct"].split()]
            rows.append(dict(scenario=mode, pair_S12=idx, hotspot=h, beta_A=a, beta_B=b,
                             D_A=da, D_B=db, change_pct=change,
                             shifted_thresholds_pct=" ".join(f"{t:g}" for t in shifts)))
    force = np.array([200., 400., 600.])
    for h in ("TC1-18", "TC2-18"):
        raw, fitted = {}, {}
        for beta in (.5, 1.):
            x, y, _ = curves[h, beta]
            nodes = np.argmin(abs(x[:, None] - 168.3 * force), axis=0)
            np.testing.assert_allclose(x[nodes], 168.3 * force, rtol=1e-13)
            predicted = np.polynomial.Polynomial.fit(x, y, 3)(x)
            error = predicted - y
            raw[beta] = np.diff(y[nodes])
            fitted[beta] = np.diff(predicted[nodes])
            residuals.append(dict(hotspot=h, beta=beta, RMSE_MPa=np.sqrt(np.mean(error**2)),
                                  max_abs_MPa=max(abs(error)), error_200_400_MPa=np.diff(error[nodes])[0],
                                  error_400_600_MPa=np.diff(error[nodes])[1]))
        for j in range(2):
            observed = raw[.5][j] - raw[1][j]
            fit = fitted[.5][j] - fitted[1][j]
            increments.append(dict(hotspot=h, Fx_lo_kN=force[j], Fx_hi_kN=force[j+1],
                                   raw_half_minus_nominal_MPa=observed,
                                   cubic_half_minus_nominal_MPa=fit, cubic_minus_raw_MPa=fit-observed))
    return {"interpolation.csv": rows, "cubic_residuals.csv": residuals, "increment_contrasts.csv": increments}


def full_record(curves, u, v, w):
    archived = read(RESULTS / "weight_assignment/weight_bounds.csv")
    span = {key: stress_range(c, u, v) for key, c in curves.items()}
    totals = {(h, b, e): damage(r, w, 1 + e) for (h, b), r in span.items()
              for e in (0., .0005, -.0005, .001, -.001)}
    rows = []
    for e in RADII:
        for t in LEVELS:
            selected = [r for r in archived if float(r["threshold_pct"]) == t and float(r["epsilon"]) == e]
            assert len(selected) == 30
            count = 0
            for r in selected:
                h, a, b = r["hotspot"], float(r["beta_A"]), float(r["beta_B"])
                lo = totals[h, a, -e] - (1+t/100) * totals[h, b, e]
                hi = totals[h, a, e] - (1+t/100) * totals[h, b, -e]
                tol = MARGIN * (totals[h, a, 0] + totals[h, b, 0])
                assert abs(lo - float(r["primary_lower"])) <= tol and abs(hi - float(r["primary_upper"])) <= tol
                flag = direction(lo-tol, hi+tol)
                assert flag == int(r["sign_primary"])
                count += abs(flag)
            rows.append(dict(epsilon=e, threshold_pct=t, pairs=len(selected), resolved=count))
    return {"record_counts.csv": rows}


def grouped_example(curves, u, v, w):
    margin, = [r for r in read(RESULTS / "margin_screen/margin_screen.csv")
               if int(r["pair_id"]) == 26 and float(r["epsilon"]) == .001]
    assert margin["hotspot"] == "TC2-18" and float(margin["beta_high"]) == 1 and float(margin["beta_low"]) == .5
    density = 1 / (2 * float(margin["epsilon"]))
    derivative = float(margin["low_min"])
    assert derivative > 0
    front = [r for r in read(RESULTS / "order_probability/order_probability.csv")
             if int(r["pair_id"]) == 26 and float(r["epsilon"]) == .001 and r["law"] == "uniform"]
    record, = [r for r in front if r["builder"] == "record"]
    nominal, half = (curves["TC2-18", b] for b in (1., .5))
    den = damage(stress_range(nominal, u, v), w)
    rows, placements = [], []
    for cells in (128, 2048):
        f = RESULTS / f"preload_analysis/case_decision_{cells}_h2_b50_100.mat"
        mat = loadmat(f, simplify_cells=True)
        g = mat["G"]
        mass = g[:, 4]
        assert abs(math.fsum(mass) / math.fsum(w) - 1) < 1e-12
        width = mass @ (mat["hi"] - mat["lo"])
        group, = [r for r in front if r["builder"] == "decision" and int(r["cells"]) == cells]
        row = dict(cells=cells, epsilon=.001, density_cap=density, derivative_floor=derivative,
                   width_at_unity=width, rhs_floor=density*width/derivative)
        for label in ("supremum", "product"):
            lower, upper = label + "_lower", label + "_upper"
            row[lower + "_pp"] = 100 * (Decimal(group[lower]) - Decimal(record[upper]))
            row[upper + "_pp"] = 100 * (Decimal(group[upper]) - Decimal(record[lower]))
        rows.append(row)
        for label, arg, side in (("A", "argmin", "lo"), ("B", "argmax", "hi")):
            x, y = mat["info"][arg].T
            assert np.all((g[:, 0] <= x) & (x <= g[:, 1]) & (g[:, 2] <= y) & (y <= g[:, 3]) & (x <= y))
            rn, rh = stress_range(nominal, x, y), stress_range(half, x, y)
            for e in RADII:
                dn, dh = damage(rn, mass, 1 - e), damage(rh, mass, 1 + e)
                if e == 0:
                    assert abs(dn - dh + mass @ mat[side]) <= MARGIN * den
                placements.append(dict(cells=cells, placement=label, source=arg, epsilon=e,
                                       nominal_damage=dn, half_damage=dh, reference=den,
                                       contrast_pct=100*(dn-dh)/den))
    return {"grouping_increment.csv": rows, "fixed_contrasts.csv": placements}


def onset():
    hp, hm = 24 / .9, 40 / 1.1
    r, s = (hp + hm) / (2 * hp), (hp + hm) / (2 * hm)
    coefficients = {"uniform": (r*s/2, min(r, s)),
                    "triangular": (2*r**2*s**2/3, 2*r**2*s**2/(r**2+s**2))}
    rows = []
    for lam in (1/32, 1/256, 1/4096):
        e = .1 / (1 - lam)
        end = (.9 * ((1+e)/1.1)**(5/3) - 1 + e) / (2*e)

        def height(x):
            return (1+e - 1.1*((1-e+2*e*x)/.9)**.6) / (2*e)

        assert 0 < end < .5 and 0 < height(0) < .5
        assert 2*(1-e)/.9 > 1 and 4**(-.2)*(1+e)/1.1 < 1
        for law, power in (("uniform", 1), ("triangular", 2)):
            c = 1 if power == 1 else 2

            def integrand(x):
                return c * power * x**(power-1) * c * height(x)**power

            def cut(x):
                return c * (x**power + height(x)**power)

            area = quad(integrand, 0, end, epsabs=1e-24, epsrel=1e-9)[0]
            opt = minimize_scalar(cut, bounds=(0, end), method="bounded", options={"xatol": 1e-14})
            assert opt.success
            maximum = min(cut(0), cut(end), opt.fun)
            for i, (dependence, value) in enumerate((("independent", area), ("maximum", maximum))):
                exponent = (2-i) * power
                lead = coefficients[law][i]
                ratio = value / lam**exponent
                rows.append(dict(normalized_excess=lam, epsilon=e, law=law, dependence=dependence,
                                 exponent=exponent, coefficient=lead, probability=value,
                                 scaled_probability=ratio, relative_error=abs(ratio/lead-1)))
    return {"asymmetric_onset.csv": rows}


def main():
    cli = argparse.ArgumentParser(description="Calculate archive decisions, response sensitivity and probability comparisons.")
    cli.add_argument("--output", required=True, type=Path, help="New output directory")
    cli.add_argument("--matlab", type=Path, help="Optional independent corner_extrema.csv from MATLAB")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable Python assertions.")
    if args.output.exists():
        cli.error("Supply a new output directory.")
    cases = read(RESULTS / "preload_analysis/query_results.csv")
    data = inputs()
    tables = {**extrema(cases, threshold_data(), args.matlab), **full_record(*data),
              **interpolation(*data), **grouped_example(*data), **onset()}
    args.output.mkdir(parents=True, exist_ok=False)
    for filename, rows in tables.items():
        write(args.output, filename, rows)


if __name__ == "__main__":
    main()

