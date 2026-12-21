from collections import defaultdict

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from full_record import first_tie, frontier, probabilities, response
from study_inputs import WELDS, arguments, damage, inputs, ranges, read, write


def altered_ranges(curve, u, v, model):
    x, y, factor = curve
    if model == "PCHIP":
        interpolant = PchipInterpolator(x, y, extrapolate=False)
        span = (interpolant(u) - interpolant(v)) * factor
        assert np.all(span >= 0)
        return span
    if model == "PWL61":
        mid = (x[:-1] + x[1:]) / 2
        xx, yy = np.empty(61), np.empty(61)
        xx[::2], xx[1::2] = x, mid
        yy[::2], yy[1::2] = y, PchipInterpolator(x, y)(mid)
        x, y = xx, yy
    elif model.startswith("omit_"):
        keep = ~np.isclose(x, float(model.split("_")[1]))
        assert keep.sum() == 30
        x, y = x[keep], y[keep]
    elif model == "axis92.5_diagnostic":
        x = x * (92.5 / 168.3)
    elif model == "cubic_LS":
        fit = np.polynomial.Polynomial.fit(x, y, 3)
        slope = fit.deriv()
        points = np.r_[x, slope.deriv().roots()]
        assert np.all(slope(points[(points >= x[0]) & (points <= x[-1])]) < 0)
        return (fit(u) - fit(v)) * factor
    else:
        assert model == "PWL31"
    return ranges((x, y, factor), u, v)


def response_checks(root, out, curves, cycles, wts):
    u, v, n, idx = cycles
    mass = wts["Mean"][idx] * n

    def evaluate(lo, hi, wt, model="PWL31"):
        return {key: np.sum(wt * damage(altered_ranges(c, lo, hi, model)))
                for key, c in curves.items()}

    base = evaluate(u, v, mass)
    original_pairs = read(root / "results/coupling_limits/onset_coefficients.csv")
    rows = []

    def append(label, D):
        for p in original_pairs:
            h = p["hotspot"]
            a, b = sorted(float(p[k]) for k in ("beta_high", "beta_low"))
            delta = 100 * (D[h, a] / D[h, b] - 1)
            original = 100 * (base[h, a] / base[h, b] - 1)
            shifted = [t for t in (-0.5, 0, 0.5) if np.sign(delta - t) != np.sign(original - t)]
            rows.append(dict(scenario=label, pair_S12=p["pair_id"], hotspot=h,
                             beta_A=a, beta_B=b, D_A=D[h, a], D_B=D[h, b],
                             change_pct=delta, shifted_thresholds_pct=" ".join(map(str, shifted))))

    append("PWL31_Mean", base)
    for model in ("PWL61", "PCHIP", "omit_33660", "omit_67320", "axis92.5_diagnostic", "cubic_LS"):
        append(model, evaluate(u, v, mass, model))
    append("reflected_axis_diagnostic", evaluate(-v, -u, mass))
    for label in ("Text", "Sheet"):
        append("PWL31_" + label, evaluate(u, v, n * wts[label][idx]))
    append("full_cycles_only", evaluate(u, v, mass * (n == 1)))
    lo, hi, m, case = np.fromfile(root / "height_sensitivity/inputs/cycles117.bin",
                                  dtype="<f8").reshape(-1, 4).T
    append("11.7m", evaluate(lo, hi, m * wts["Mean"][case.astype(int) - 1]))
    assert len(rows) == 360
    write(out / "response_checks.csv", rows)
    return base


def count_queries(root, out, base):
    table = read(root / "results/threshold_decisions/threshold_comparison.csv")
    assert len(table) == 4368
    cases = defaultdict(dict)
    for row in table:
        h = row["hotspot"]
        a, b, threshold = (float(row[c]) for c in ("beta_A", "beta_B", "threshold_pct"))
        target = base[h, a] - (1 + threshold / 100) * base[h, b]
        lo, hi = float(row["lower"]), float(row["upper"])
        tol = 1e-10 * base[h, b]
        assert abs(float(row["direct_target"]) - target) < tol
        assert lo - tol <= target <= hi + tol
        resolved = lo > 0 or hi < 0
        assert resolved == bool(int(row["resolved"]))
        assert not resolved or (target > 0) == (lo > 0)
        if row["method"] == "sharp":
            key = (row["case_id"], h, a, b, threshold)
            assert row["construction"] not in cases[key]
            cases[key][row["construction"]] = int(resolved)
    assert len(cases) == 546
    tally = defaultdict(list)
    for key, decisions in cases.items():
        direct, combined = decisions["direct_functional"], decisions["separate_combination"]
        assert direct >= combined
        tally[key[1:]].append((direct, combined))
    rows = []
    for (h, a, b, threshold), counts in sorted(tally.items()):
        d, c = np.sum(counts, axis=0)
        rows.append(dict(hotspot=h, beta_A=a, beta_B=b, threshold_pct=threshold,
                         n_designs=len(counts), direct_functional=d, separate_combination=c,
                         added_decisions=d-c))
    assert len(rows) == 90
    for key in ("direct_functional", "separate_combination", "added_decisions"):
        print(key, "tasks", sum(r[key] for r in rows), "distinct", sum(r[key] > 0 for r in rows))
    write(out / "paired_counts.csv", rows)


def check_weights(root, out, curves, history, cycles, wts):
    u, v, n, idx = cycles
    normal = np.array([r["DLC"] == "dlc1.2" for r in history])[idx]
    reference = read(root / "results/order_probability/order_probability.csv")
    rows = []
    for label, wt in wts.items():
        mass = n * wt[idx]
        for h in WELDS:
            r, s = [ranges(curves[h, beta], u, v) for beta in (0.5, 1.)]
            a, b = response(r, mass), response(s, mass)
            high, low = (a, b) if a(1) > b(1) else (b, a)
            tie = first_tie(high, low)
            x, vtail = frontier(high, low, .001, 2 ** 16)
            ind, maximum, err, step = probabilities(x, vtail)
            p, q, _, _ = probabilities(x[::4], vtail[::4])
            assert abs(p - ind) < 2e-10 and abs(q - maximum) < 1e-8
            if label == "Mean":
                rec, = [z for z in reference if z["builder"] == "record" and z["hotspot"] == h
                        and float(z["beta_A"]) == .5 and float(z["beta_B"]) == 1
                        and float(z["epsilon"]) == .001 and z["law"] == "uniform"]
                for tag, value in (("product", ind), ("supremum", maximum)):
                    assert float(rec[tag + "_lower"]) <= value <= float(rec[tag + "_upper"])
            nominal = mass * damage(s)
            rows.append(dict(weights=label, hotspot=h, beta_A=.5, beta_B=1,
                             change_pct=100 * (a(1) / b(1) - 1),
                             critical_amplitude_pct=100 * tie, P_ind_pct=100 * ind,
                             P_max_grid_pct=100 * maximum, P_ind_half_grid_error_pp=100 * err,
                             P_max_grid_error_pp=100 * step,
                             nominal_halfcycle_share_pct=100 * nominal[n == .5].sum() / nominal.sum(),
                             nominal_dlc12_share_pct=100 * nominal[normal].sum() / nominal.sum(),
                             P_ind_grid_change_pp=100 * abs(p - ind),
                             P_max_grid_change_pp=100 * abs(q - maximum)))
    write(out / "weight_checks.csv", rows)


def check_ordinates(out, curves, cycles, wts, base):
    u, v, n, idx = cycles
    mass = wts["Mean"][idx] * n
    rows = []
    for h in WELDS:
        x, y, factor = curves[h, 0.5]
        for k in np.flatnonzero((x >= 0) & (x <= 134641)):
            def contrast(delta):
                z = y.copy()
                z[k] += delta
                r = ranges((x, z, factor), u, v)
                return 100 * (np.sum(mass * damage(r)) / base[h, 1] - 1)

            baseline = contrast(0.)
            shift, residual = "", ""
            for direction in (1., -1.):
                if baseline * contrast(direction) <= 0:
                    lo, hi = sorted([0., direction])
                    shift = brentq(contrast, lo, hi, xtol=1e-12)
                    residual = contrast(shift)
                    assert abs(residual) < 1.e-9
                    break
            rows.append(dict(hotspot=h, moment_kNm=round(x[k]), raw_MPa=y[k],
                             baseline_pct=baseline, minus_012_MPa_pct=contrast(-.12),
                             plus_012_MPa_pct=contrast(.12),
                             one_tie_shift_within_1_MPa=shift, tie_residual_pct=residual))
    write(out / "ordinate_checks.csv", rows)


def main():
    root, out = arguments('Response, history assignment and threshold diagnostics for the submitted data.')
    curves, history, wts, cycles = inputs(root)
    base = response_checks(root, out, curves, cycles, wts)
    count_queries(root, out, base)
    check_weights(root, out, curves, history, cycles, wts)
    check_ordinates(out, curves, cycles, wts, base)


if __name__ == "__main__":
    main()

