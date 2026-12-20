import argparse
import csv
from pathlib import Path

import numpy as np

COLUMNS = (2, 4, 8, 10, 14, 16)
HEIGHTS = (0, 11.5, 23)


def main():
    parser = argparse.ArgumentParser(description='Check consistency of moment and shear signs in the simulated tower histories.')
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled.")
    with (args.root / "data/derived_provenance/case_weight_alignment.csv").open(
            encoding="utf-8-sig", newline="") as f:
        histories = list(csv.DictReader(f))
    assert len(histories) == len({r["path"] for r in histories}) == 342
    records = [[], []]
    for row in histories:
        path = args.root / "data/source_originals" / row["path"].replace("\\", "/")
        with path.open("rb") as f:
            f.readline()
            f.readline()
            labels = f.readline().decode("ascii").strip().split("\t")
            units = f.readline().decode("ascii").strip().split()
            assert [labels[i].strip("' ") for i in COLUMNS] == [
                f"Tower {component}, Tower station height= {height}m"
                for height in HEIGHTS for component in ("My", "Fx")]
            assert [units[i] for i in COLUMNS] == ["Nm", "N"] * 3
            loads = np.loadtxt(f, usecols=COLUMNS)
        assert loads.shape == (int(row["n_rows"]), 6) and np.isfinite(loads).all()
        for j in (0, 1):
            low_m, low_f, high_m, high_f = loads[:, 2*j:2*j+4].T
            a = low_m - high_m
            b = (HEIGHTS[j+1] - HEIGHTS[j]) * (low_f + high_f) / 2
            records[j].append([len(a), np.sum(a*a), np.sum((a-b)**2), np.sum((a+b)**2),
                               np.corrcoef(a, b)[0, 1]])

    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "moment_shear.csv").open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["z_low_m", "z_high_m", "n_histories", "n_times",
                         "direct_error_pct", "reflected_error_pct", "min_history_correlation"])
        for j, rows in enumerate(records):
            counts, norm2, err2, reverse2, corr = np.array(rows).T
            assert np.isfinite(corr).all()
            direct = 100 * np.sqrt(err2.sum()/norm2.sum())
            reflected = 100 * np.sqrt(reverse2.sum()/norm2.sum())
            writer.writerow([HEIGHTS[j], HEIGHTS[j+1], len(rows), int(counts.sum()),
                             f"{direct:.8f}", f"{reflected:.8f}", f"{corr.min():.9f}"])


if __name__ == "__main__":
    main()

