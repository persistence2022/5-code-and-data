import argparse
import csv
import json
from pathlib import Path

import numpy as np

KNEE = 90.0 * 0.2 ** (1 / 3)
WELDS = ("TC1-18", "TC2-18")
WEIGHTS = {"Mean": "weight_total", "Text": "weight_original", "Sheet": "weight_xlsx_original"}


def arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2],
                        help="Path to the Data and Code directory")
    parser.add_argument("--output", type=Path, required=True, help="Directory for new CSV files")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled.")
    args.output.mkdir(exist_ok=True, parents=True)
    return args.root.resolve(), args.output.resolve()


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"{path.name}: {len(rows)} rows")


def inputs(root):
    meta = json.loads((root / "data/source_metadata.json").read_text("utf-8-sig"))
    curves = {}
    for i in meta["pre"]:
        c = meta["curves"][i - 1]
        x, y = np.asarray(c["x"]), np.asarray(c["y"])
        assert len(x) == len(y) == 31 and np.all(np.diff(x) > 0) and np.all(np.diff(y) < 0)
        curves[c["hotspot"], float(c["preload"])] = (x, y, c["stressFactor"])
    history = read(root / "data/derived_provenance/case_weight_alignment.csv")
    u, v, n, case = np.fromfile(root / "height_sensitivity/inputs/cycles115.bin",
                                dtype="<f8").reshape(-1, 4).T
    idx = case.astype(int) - 1
    assert len(history) == 342 and len(u) == 181009 and np.all(v >= u)
    assert np.array_equal(idx + 1, case) and set(idx) == set(range(342))
    assert set(n) == {0.5, 1.0} and len(curves) == 12
    weights = {}
    for tag, col in WEIGHTS.items():
        q = np.array([float(r[col]) for r in history])
        assert np.all(q >= 0) and q.sum() > 0
        weights[tag] = q / q.sum()
    assert np.count_nonzero([float(r[WEIGHTS["Text"]]) != float(r[WEIGHTS["Sheet"]])
                             for r in history]) == 93
    original = np.fromfile(root / "data/original_cycles.bin", dtype="<f8").reshape(-1, 3)
    assert np.array_equal(original[:, :2], np.column_stack((u, v)))
    np.testing.assert_allclose(weights["Mean"][idx] * n, original[:, 2], rtol=1e-13, atol=1e-18)
    return curves, history, weights, (u, v, n, idx)


def ranges(curve, u, v):
    x, y, factor = curve
    assert x[0] <= u.min() <= v.max() <= x[-1] and np.all(np.diff(y) < 0)
    return (np.interp(u, x, y) - np.interp(v, x, y)) * factor


def damage(r):
    z = r / KNEE
    return np.minimum(z ** 3, z ** 5) * 1.e-7

