"""Reconstruct the load, slope, threshold and calibration comparisons."""
import argparse
import csv
from collections import defaultdict
from decimal import Decimal
import json
from pathlib import Path
import runpy

import numpy as np
from numpy.polynomial import Polynomial


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def read(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(folder, name, header, rows):
    with (folder / name).open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            writer.writerow([f"{v:.12g}" if isinstance(v, (float, np.floating)) else v
                             for v in row])


def stress_tables():
    data = runpy.run_path(str(HERE.parent / "legacy_comparison/compare.py"))
    force, stress, _ = data["read_book"](ROOT)
    moment = (180.0 - 11.7) * force
    meta = json.loads((ROOT / "data/source_metadata.json").read_text("utf-8-sig"))
    curves = {r["name"]: r for r in meta["curves"]}
    attribution = read("figures/data/Fig09_interval_attribution.csv")
    nodes = np.flatnonzero(np.isin(force, [200, 400, 600]))
    np.testing.assert_array_equal(force[nodes], [200, 400, 600])
    loads, increments, slopes, shares = [], [], [], []
    for i, weld in enumerate(data["WELDS"]):
        ref = curves["MY::" + weld]
        np.testing.assert_allclose(ref["x"], moment, rtol=1e-12)
        for j, level in enumerate(data["LEVELS"]):
            series = curves[f"PRELOAD::{weld}-{level}"]
            np.testing.assert_allclose(series["x"], moment, rtol=1e-12)
            np.testing.assert_allclose(series["y"], stress[i, j], rtol=1e-12)
            fit = Polynomial.fit(moment, -stress[i, j], 3)
            candidates = [moment.min(), moment.max()]
            candidates += [z for z in fit.deriv(2).roots()
                           if moment.min() < z < moment.max()]
            zmin = min(candidates, key=fit.deriv())
            slopes.append((weld, level, zmin, fit.deriv()(zmin)))
        y_nom, y_half = stress[i, 0], stress[i, -1]
        for k in nodes:
            loads.append((weld, force[k], moment[k], y_nom[k], y_half[k]))
        selected = [r for r in attribution if r["hotspot"] == weld
                    and float(r["beta_A"]) == 0.5 and float(r["beta_B"]) == 1]
        if len(selected) != len(moment) - 1:
            raise ValueError("Incomplete interval decomposition")
        all_intervals = sum(float(r["contribution_pct_DB"]) for r in selected)
        subtotal = 0.0
        for a, b in zip(nodes, nodes[1:]):
            row, = [r for r in selected
                    if np.isclose(float(r["load_lo_kNm"]), moment[a])
                    and np.isclose(float(r["load_hi_kNm"]), moment[b])]
            d0, d1, dref = (y[b] - y[a] for y in (y_nom, y_half, ref["y"]))
            contribution = float(row["contribution_pct_DB"])
            correction = (28.0 / 25.0)**0.2 * 1.1 * 1.15
            np.testing.assert_allclose(-correction * (d1 - d0) / (moment[b] - moment[a]),
                                       float(row["slope_difference_MPa_per_kNm"]), rtol=1e-10)
            increments.append((weld, force[a], force[b], d0, d1, d1 - d0, dref,
                               abs(dref - d0), contribution))
            subtotal += contribution
        shares.append((weld, subtotal, all_intervals, 100 * subtotal / all_intervals))
    return {
        "load_response.csv": ("hotspot Fx_kN My_kNm raw_nominal_MPa raw_half_MPa", loads),
        "signed_increments.csv": (
            "hotspot Fx_lo_kN Fx_hi_kN nominal_MPa half_MPa half_minus_nominal_MPa "
            "MY_MPa abs_MY_minus_nominal_MPa contribution_pct_DB", increments),
        "attribution.csv": (
            "hotspot subtotal_pct_DB total_pct_DB share_of_net_change_pct", shares),
        "cubic_derivatives.csv": (
            "hotspot preload_pct location_kNm min_oriented_derivative_MPa_per_kNm", slopes),
    }


def thresholds():
    cases = defaultdict(dict)
    for r in read("results/threshold_decisions/threshold_comparison.csv"):
        if r["method"] != "sharp":
            continue
        key = (r["hotspot"], r["beta_A"], r["beta_B"], float(r["threshold_pct"]))
        label = key, r["case_id"]
        method = r["construction"]
        if method in cases[label] or int(r["relative_denominator_positive"]) != 1:
            raise ValueError(label)
        low, high = float(r["lower"]), float(r["upper"])
        direction = int(low > 0) - int(high < 0)
        if low > high or abs(direction) != int(r["resolved"]):
            raise ValueError(label)
        cases[label][method] = direction
    pairs = []
    for (key, _), results in cases.items():
        direct, separate = results["direct_functional"], results["separate_combination"]
        if (separate and separate != direct) or (key[-1] == 0 and direct != separate):
            raise ValueError(key)
        pairs.append((key, abs(direct), abs(separate)))
    totals = []
    for name, allowed in [("-0.5", [-0.5]), ("0", [0]), ("0.5", [0.5]),
                          ("nonzero", [-0.5, 0.5]), ("all", [-0.5, 0, 0.5])]:
        subset = [(key, d, s) for key, d, s in pairs if key[-1] in allowed]
        keys = {k for k, _, _ in subset}
        counts = []
        for j in (1, 2):
            groups = defaultdict(list)
            for row in subset:
                groups[row[0]].append(row[j])
            counts.extend([sum(any(v) for v in groups.values()),
                           sum(all(v) for v in groups.values())])
        nd, ns = (sum(row[j] for row in subset) for j in (1, 2))
        gains = len({key for key, d, s in subset if d > s})
        totals.append((name, len(subset), nd, ns, nd - ns, 100 * (nd - ns) / len(subset),
                       len(keys), gains, *counts))
    return {"threshold_counts.csv": (
        "threshold_pct comparisons direct separate gain gain_pp distinct_keys "
        "keys_with_gain direct_any direct_all separate_any separate_all", totals)}


def calibration():
    classes = defaultdict(list)
    for r in read("results/margin_screen/margin_screen.csv"):
        e = float(r["epsilon"])
        if e < float(r["critical_lower"]):
            category = "below"
        elif e > float(r["critical_upper"]):
            category = "above"
        else:
            raise ValueError("The critical interval overlaps the prescribed scale radius.")
        classes[e, category].append(r)
    margin = []
    for e in sorted({e for e, _ in classes}):
        below, above = classes[e, "below"], classes[e, "above"]
        if any(float(row[k]) != 0 for row in below for k in row if k.endswith("_cap")):
            raise ValueError("Nonzero cap below the first tie")
        margin.append((100 * e, len(below), len(above),
                       max(float(row["slope_deviation"]) for row in above)))
    probability = []
    for r in read("results/order_probability/order_probability.csv"):
        if float(r["beta_A"]) == 0.5 and float(r["beta_B"]) == 1:
            bounds = [100 * Decimal(r[k]) for k in ("product_lower", "product_upper",
                                                    "supremum_lower", "supremum_upper")]
            probability.append((r["hotspot"], 100 * float(r["epsilon"]), r["law"],
                                r["builder"], r["cells"], r["intervals"], *bounds))
    return {
        "calibration_regimes.csv": (
            "radius_pct below_first_tie above_first_tie max_slope_deviation_above", margin),
        "loss_probabilities.csv": (
            "hotspot radius_pct law builder cells intervals independent_lower_pct "
            "independent_upper_pct supremum_lower_pct supremum_upper_pct", probability),
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, required=True, help="New destination directory")
    target = cli.parse_args().output
    tables = {**stress_tables(), **thresholds(), **calibration()}
    target.mkdir(parents=True, exist_ok=False)
    for name, (header, rows) in tables.items():
        write(target, name, header, rows)


if __name__ == "__main__":
    main()

