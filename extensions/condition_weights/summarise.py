import argparse
import csv
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path


def read_conditions(root):
    source = root / 'data/derived_provenance/case_weight_alignment.csv'
    with source.open(encoding='utf-8-sig', newline='') as stream:
        records = list(csv.DictReader(stream))
    if len(records) != 342 or len({r['original'] for r in records}) != 342:
        raise ValueError('Expected 342 distinct histories')
    groups = defaultdict(list)
    for i, r in enumerate(records):
        key = (r['DLC'], Decimal(r['wind_speed_mps']), Decimal(r['yaw_deg']),
               Decimal(r['record_duration_s']))
        groups[key].append(i)
    if Counter(map(len, groups.values())) != {6: 56, 1: 6}:
        raise ValueError('Unexpected loading conditions')
    return records, dict(sorted(groups.items()))


def weights(records, indices, column):
    result = [Decimal(records[i][column]) for i in indices]
    if not all(x.is_finite() and x > 0 for x in result):
        raise ValueError('Occurrence weights must be finite and positive')
    return result


def decimal_value(x):
    return format(x.normalize(), 'f')


def summarise(records, groups):
    total = sum(weights(records, range(len(records)), 'weight_total'))
    conditions, cases = [], defaultdict(list)
    for key, indices in groups.items():
        dlc, speed, yaw, duration = key
        raw = weights(records, indices, 'weight_original')
        sheet = weights(records, indices, 'weight_xlsx_original')
        primary = weights(records, indices, 'weight_total')
        if sorted(raw) != sorted(sheet) or len(set(primary)) != 1:
            raise ValueError(f'Inconsistent registers for {key}')
        seeds = [records[i]['original_seed'] for i in indices]
        if len(indices) > 1 and ('' in seeds or len(set(seeds)) != len(indices)):
            raise ValueError(f'Unexpected seed identifiers for {key}')
        row = {
            'DLC': dlc,
            'wind_speed_mps': decimal_value(speed),
            'yaw_deg': decimal_value(yaw),
            'duration_s': decimal_value(duration),
            'histories': len(indices),
            'distinct_seed_ids': len(set(seeds) - {''}),
            'distinct_occurrence_weights': len(set(raw)),
            'weight_min': decimal_value(min(raw)),
            'weight_max': decimal_value(max(raw)),
            'weight_sum': decimal_value(sum(raw)),
            'weight_mean': format(sum(raw) / len(raw), '.12f'),
            'register_differences': sum(x != y for x, y in zip(raw, sheet)),
            'primary_per_history': decimal_value(primary[0]),
            'primary_sum': decimal_value(sum(primary)),
            'primary_share_pct': format(100 * sum(primary) / total, '.12f')
        }
        conditions.append(row)
        cases[dlc[:6]].append(row)
    totals = []
    for dlc, rows in sorted(cases.items()):
        mass = sum(Decimal(r['primary_sum']) for r in rows)
        totals.append({
            'DLC': dlc,
            'conditions': len(rows),
            'histories': sum(r['histories'] for r in rows),
            'register_differences': sum(r['register_differences'] for r in rows),
            'weight_sum': decimal_value(sum(Decimal(r['weight_sum']) for r in rows)),
            'primary_sum': decimal_value(mass),
            'primary_share_pct': format(100 * mass / total, '.12f')
        })
    return conditions, totals


def write_table(path, rows):
    with path.open('x', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    records, groups = read_conditions(args.root)
    conditions, totals = summarise(records, groups)
    args.output.mkdir(parents=True, exist_ok=False)
    write_table(args.output / 'condition_weights.csv', conditions)
    write_table(args.output / 'dlc_weights.csv', totals)


if __name__ == '__main__':
    main()
