from argparse import ArgumentParser
from csv import reader, writer
from math import fsum, isfinite
from pathlib import Path

WINDOWS = (100, 200, 400)
HEADERS = (
    "file", "dlc", "wind_speed_mps", "yaw_deg", "samples_per_window",
    "initial_mean_My_kNm", "final_mean_My_kNm", "change_My_kNm",
    "initial_mean_Fx_kN", "final_mean_Fx_kN", "change_Fx_kN"
)


def station_channels(source):
    with source.open(encoding="ascii", newline="") as stream:
        lines = reader(stream, delimiter="\t")
        name = next(lines)[0].strip()
        next(lines)
        labels = [field.strip("' ") for field in next(lines)]
        units = [field.strip() for field in next(lines)]
        moment = labels.index("Tower My, Tower station height= 11.5m")
        shear = labels.index("Tower Fx, Tower station height= 11.5m")
        if name != source.name or (units[moment], units[shear]) != ("Nm", "N"):
            raise ValueError(f"Unexpected header in {source}")
        samples = [(float(row[moment]), float(row[shear])) for row in lines if row]
    if len(samples) < 2 * max(WINDOWS) or not all(isfinite(v) for pair in samples for v in pair):
        raise ValueError(f"Invalid record in {source}")
    return tuple(zip(*samples))


def means(values, n):
    first = fsum(values[:n]) / (1000 * n)
    last = fsum(values[-n:]) / (1000 * n)
    return first, last, last - first


def rows(root):
    for dlc in ("3.1", "4.1"):
        for speed in (3, 12, 20):
            name = f"{dlc}d0v{speed}.txt"
            source, = (root / "data" / "source_originals").rglob(name)
            moment, shear = station_channels(source)
            for n in WINDOWS:
                values = means(moment, n) + means(shear, n)
                yield (name, dlc, speed, 0, n, *(f"{v:.8f}" for v in values))


def main():
    folder = Path(__file__).resolve().parent
    parser = ArgumentParser()
    parser.add_argument("--root", type=Path, default=folder.parents[1])
    parser.add_argument("--output", type=Path, default=folder / "station_load_changes.csv")
    args = parser.parse_args()
    results = list(rows(args.root))
    with args.output.open("w", encoding="utf-8", newline="") as stream:
        table = writer(stream, lineterminator="\n")
        table.writerow(HEADERS)
        table.writerows(results)


if __name__ == "__main__":
    main()
