import argparse
import csv
from pathlib import Path

import numpy as np
from openpyxl import load_workbook


WELDS = ("TC1-18", "TC2-18")
LEVELS = (100, 90, 80, 70, 60, 50)


def read_book(root):
    book, = (root / "data/source_originals").rglob("荷载-热点应力全曲线-预紧力松弛.xlsx")
    wb = load_workbook(book, read_only=True, data_only=False)
    try:
        rows = list(wb["变化曲线"].values)
        assert rows[0] == ("preload", *WELDS)
        assert tuple(r[0] for r in rows[1:]) == LEVELS
        assert all(isinstance(v, (int, float)) for r in rows[1:] for v in r)
        old = np.asarray(rows[1:], dtype=float)[:, 1:].T
        assert np.all(old > 0)
        stress = []
        for h in WELDS:
            grid = list(wb[h[:3] + "-FX控制-预紧力"].values)
            assert grid[0] == ("FX", *(f"{h}-{v}" for v in LEVELS))
            raw = [list(row) for row in grid[1:]]
            if h == "TC1-18":

                assert raw[3][1] == "=0.5*(B4+B6)" and raw[3][0] == -2400
                raw[3][1] = 0.5 * (raw[2][1] + raw[4][1])
            assert all(isinstance(v, (int, float)) for r in raw for v in r)
            data = np.asarray(raw, dtype=float)
            assert data.shape == (31, 7)
            fx = data[:, 0]
            np.testing.assert_array_equal(fx, np.arange(-3000, 3001, 200))
            stress.append(data[:, 1:].T)
    finally:
        wb.close()
    return fx, np.asarray(stress), old


def current(root, fx, stress):
    u, v, weight = np.load(root / "data/independent_MY_cycles.npy", allow_pickle=False).T
    assert len(weight) == 181009 and np.all(u <= v) and np.all(weight >= 0)
    moment = fx * 168.3
    assert moment.min() <= u.min() and v.max() <= moment.max()
    assert np.all(np.diff(stress, axis=-1) < 0)
    correction = (28.0/25.0)**0.2 * 1.1 * 1.15
    knee = 90 * 0.2**(1.0/3.0)
    damage = np.zeros(stress.shape[:2])
    for idx in np.ndindex(damage.shape):

        delta = np.interp(u, moment, stress[idx]) - np.interp(v, moment, stress[idx])
        z = correction * delta / knee
        damage[idx] = np.sum(weight * np.where(z <= 1, z**5, z**3)) / 1e7
    with (root / "data/publication_tables/Table_S8_height_sensitivity.csv").open(
            encoding="utf-8-sig", newline="") as f:
        ref = {(r["hotspot"], round(100*float(r["beta_A"]))): float(r["damage115_A"])
               for r in csv.DictReader(f)}
    assert len(ref) == 12
    target = [[ref[h, q] for q in LEVELS] for h in WELDS]
    np.testing.assert_allclose(damage, target, rtol=1e-10, atol=0)
    return damage


def relative(damage):
    return 100 * (damage / damage[:, :1] - 1)


def save(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description='Compare recorded thesis totals with a fresh calculation from the PRELOAD sheets.')
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--thesis", type=Path, help="Optional local PDF of the 2025 thesis")
    args = parser.parse_args()
    fx, stress, old = read_book(args.root)
    new = current(args.root, fx, stress)
    before, after = relative(old), relative(new)
    records = []
    for i, h in enumerate(WELDS):
        for j, level in enumerate(LEVELS):
            cell = "BC"[i] + str(j+2)
            records.append([h, level, cell, f"{before[i,j]:.6f}", f"{after[i,j]:.6f}",
                            f"{after[i,j] - before[i,j]:.6f}"])
    if args.thesis:
        from check_plots import inspect
        summary = inspect(args.thesis, fx, stress, old)
    args.output.mkdir(parents=True, exist_ok=False)
    save(args.output / "preload_comparison.csv",
         "hotspot preload_pct workbook_cell workbook_change_pct current_change_pct "
         "current_minus_workbook_pp", records)
    if args.thesis:
        save(args.output / "plot_checks.csv",
             "hotspot n_stress_points fitted_plot_arm_m max_abs_My_minus_92p5Fx_kNm "
             "max_abs_stress_difference_MPa n_damage_points max_abs_damage_difference "
             "matches_at_four_decimals", summary)
    print("Verified all twelve current damage sums against Table S8.")


if __name__ == "__main__":
    main()

