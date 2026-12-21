import argparse
import json
from pathlib import Path

import numpy as np

from summarise import read_conditions, write_table


def history_ranges(root, records):
    path = root / 'height_sensitivity/inputs/cycles115.bin'
    cycles = np.fromfile(path, dtype='<f8').reshape(-1, 4)
    if cycles.shape != (181009, 4) or set(cycles[:, 2]) != {0.5, 1.0}:
        raise ValueError('Unexpected rainflow cycle format')
    history = cycles[:, 3].astype(np.int64) - 1
    if not np.array_equal(np.unique(history), np.arange(len(records))):
        raise ValueError('History index mismatch')
    meta = json.loads((root / 'data/source_metadata.json').read_text(encoding='utf-8-sig'))
    responses = {}
    for index in meta['pre']:
        curve = meta['curves'][index - 1]
        preload = float(curve['preload'])
        if preload not in (0.5, 1.0):
            continue
        x, y = curve['x'], curve['y']
        if cycles[:, 0].min() < min(x) or cycles[:, 1].max() > max(x):
            raise ValueError('Cycle outside response domain')
        stress = np.interp(cycles[:, :2], x, y)
        responses[curve['hotspot'], preload] = (
            np.abs(stress[:, 0] - stress[:, 1]) * curve['stressFactor']
        )

    def damage(weld, preload, scale):
        r = scale * responses[weld, preload]
        d = np.minimum((r / 90.0) ** 3 / 2e6, (r / (90.0 / np.cbrt(5.0))) ** 5 / 1e7)
        return np.bincount(history, weights=cycles[:, 2] * d, minlength=len(records))

    return damage


def allocations(records, groups):
    primary = np.array([float(r['weight_total']) for r in records])
    primary /= primary.sum()
    production = np.array([r['DLC'] == 'dlc1.2' for r in records])
    mass = primary[production].sum()
    labels, vertices = [], []
    for (dlc, speed, yaw, _), indices in groups.items():
        if dlc != 'dlc1.2':
            continue
        row = primary.copy()
        row[production] = 0.0
        row[indices] = mass / len(indices)
        labels.append((speed, yaw))
        vertices.append(row)
    if len(vertices) != 27 or not np.allclose(np.sum(vertices, axis=1), 1.0):
        raise ValueError('Expected 27 complete allocations')
    return labels, np.array(vertices)


def contrasts(root, records, groups):
    damage = history_ranges(root, records)
    labels, matrix = allocations(records, groups)
    rows, summary = [], []
    for weld, higher, lower in [('TC1-18', 0.5, 1.0), ('TC2-18', 1.0, 0.5)]:
        reference = matrix @ damage(weld, 1.0, 1.0)
        for amplitude_pct in (0.0, 0.05, 0.10):
            e = amplitude_pct / 100
            contrast = matrix @ (damage(weld, higher, 1 - e) - damage(weld, lower, 1 + e))
            pct = 100 * contrast / reference
            if e == 0 and np.min(contrast) <= 0:
                raise ValueError('Reference ordering varies across vertices')
            signs = np.sign(contrast).astype(int)
            for i, (speed, yaw) in enumerate(labels):
                rows.append({
                    'weld': weld,
                    'amplitude_pct': format(amplitude_pct, '.2f'),
                    'wind_speed_mps': speed,
                    'yaw_deg': yaw,
                    'preload_fraction_of_higher_damage_state': higher,
                    'preload_fraction_of_lower_damage_state': lower,
                    'nominal_damage_at_unit_scales': format(reference[i], '.15g'),
                    'adverse_contrast': format(contrast[i], '.15g'),
                    'adverse_contrast_pct': format(pct[i], '.12f'),
                    'corner_order': {1: 'preserved', 0: 'tie', -1: 'reversed'}[signs[i]]
                })
            summary.append({
                'weld': weld,
                'amplitude_pct': format(amplitude_pct, '.2f'),
                'preserved_at_corner': np.sum(signs > 0),
                'reversed_at_corner': np.sum(signs < 0),
                'tied_at_corner': np.sum(signs == 0),
                'admit_tie_in_box': np.sum(signs <= 0),
                'contrast_min': format(contrast.min(), '.15g'),
                'contrast_max': format(contrast.max(), '.15g'),
                'contrast_min_pct': format(pct.min(), '.12f'),
                'contrast_max_pct': format(pct.max(), '.12f')
            })
    return rows, summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    rows, summary = contrasts(args.root, *read_conditions(args.root))
    args.output.mkdir(parents=True, exist_ok=False)
    write_table(args.output / 'vertices.csv', rows)
    write_table(args.output / 'vertex_summary.csv', summary)


if __name__ == '__main__':
    main()
