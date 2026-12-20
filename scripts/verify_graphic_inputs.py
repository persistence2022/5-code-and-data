import csv
import json
from itertools import product
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[1]
tables = root / 'figures' / 'data'
tolerance = 1e-10
knee = 90 / np.cbrt(5.0)

def table(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))

def require(condition, label):
    if not condition:
        raise ValueError(label)

def inputs():
    data = root / 'data'
    curves = json.loads((data / 'source_metadata.json').read_text(encoding='utf-8-sig'))
    x, y, weig = np.fromfile(data / 'original_cycles.bin', dtype='<f8').reshape(-1, 3).T
    require(len(x) == 181009 and np.all(x <= y) and np.all(weig >= 0), 'Loaded cycle data')
    require(np.isfinite(x + y + weig).all(), 'Nonfinite cycle values')
    values = {}
    for i in curves['pre']:
        c = curves['curves'][i-1]
        grid = np.asarray(c['x'])
        stress = np.asarray(c['y']) * c['stressFactor']
        require(np.all(np.diff(grid) > 0) and grid[0] <= x.min() and grid[-1] >= y.max(), 'Interpolation domain')
        key = c['hotspot'], float(c['preload'])
        require(key not in values, 'Repeated response key')
        values[key] = abs(np.interp(y, grid, stress) - np.interp(x, grid, stress))
    require(len(values) == 12, 'Expected twelve responses')
    return values, weig

def damage(ranges, weights, factor=1.0):
    r = factor * ranges
    value = np.where(r >= knee, (r / 90)**3 / 2e6, (r / knee)**5 / 1e7)
    return float(np.sum(weights * value, dtype=np.longdouble))

def compare_totals(spot, ranges, weights):
    ref = damage(ranges[spot, 1.0], weights)
    require(ref > 0, 'Positive reference damage')
    terms = table(tables / 'Fig09_interval_attribution.csv')
    overview = table(tables / 'Fig10_preload_competition_data.csv')
    locations = table(tables / 'Fig11_interval_contribution_data.csv')
    errors = []
    for beta in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        def match(row):
            return row['hotspot'] == spot and float(row['beta_A']) == beta
        expected, = [float(row['change_pct']) / 100 for row in overview if match(row)]
        total = damage(ranges[spot, beta], weights) / ref - 1
        errors.append(abs(total - expected))
        for data in (terms, locations):
            parts = [r for r in data if match(r)]
            require(sorted(int(r['interval']) for r in parts) == list(range(1,31)), 'Interval order')
            errors.append(abs(sum(float(r['contribution_pct_DB']) for r in parts) / 100 - total))
            require(all(float(r['damage_contribution']) == 0 for r in parts if int(r['interval']) not in range(12,21)), 'Outside contribution window')
    require(max(errors) < tolerance, 'Load-interval totals')
    return max(errors)

def compare_scales(spot, ranges, weights):
    a, b = ranges[spot, 0.5], ranges[spot, 1.0]
    ref = damage(b, weights)
    require(ref > 0, 'Positive reference damage')
    def contrast(x, y):
        return (damage(a, weights, x) - damage(b, weights, y)) / ref
    lo, hi = 0.999, 1.001
    rows = table(tables / 'FigS09_zero_contours.csv')
    points = np.asarray([(float(row['scale_A']), float(row['scale_B'])) for row in rows if row['hotspot'] == spot])
    require(points.shape == (9, 2) and np.all(np.diff(points, axis=0) > 0), 'Boundary order')
    require(np.min(points) >= lo and np.max(points) <= hi, 'Admissible scale square')
    require(min(abs(points[0] - lo)) < 1e-12 and min(abs(points[-1] - hi)) < 1e-12, 'Boundary ends')
    midpoints = (points[1:] + points[:-1]) / 2
    error = max(abs(contrast(x, y)) for x, y in np.vstack((points, midpoints)))
    require(error < tolerance, 'Equal-damage coordinates')
    corner = [contrast(x, y) for x, y in product((lo, hi), repeat=2)]
    breaks = np.concatenate([knee / r[r > 0] for r in (a, b)])
    knots = np.unique(np.r_[lo, 1.0, hi, breaks[(breaks > lo) & (breaks < hi)]])
    candidates = list(knots)
    for left, right in zip(knots, knots[1:]):
        def branches(r):
            fifth = r * (left + right) / 2 < knee
            return np.sum(weights[fifth] * (r[fifth] / knee)**5 / 1e7), np.sum(weights[~fifth] * (r[~fifth] / 90)**3 / 2e6)
        p, q = np.subtract(branches(a), branches(b))
        if p*q < 0:
            stationary = np.sqrt(-3*q / (5*p))
            if left < stationary < right:
                candidates.append(stationary)
    diagonal = [contrast(z, z) for z in candidates]
    expected, = [r for r in table(root / 'results/scale_dependence/scale_dependence.csv')
                 if r['hotspot'] == spot and float(r['beta_A']) == 0.5 and float(r['beta_B']) == 1.0 and float(r['epsilon']) == 0.001]
    values = dict(common_min_pct=min(diagonal), common_max_pct=max(diagonal),
                  free_min_pct=min(corner), free_max_pct=max(corner), nominal_pct=contrast(1.0, 1.0))
    gap = max(abs(v - float(expected[k]) / 100) for k, v in values.items())
    require(gap < tolerance and min(diagonal)*max(diagonal) > 0 and min(corner) < 0 < max(corner), 'Scale bounds')
    return dict(maximum_residual=error, maximum_bound_difference=gap, diagonal_candidates=len(candidates),
                results_in_percent={k:100*v for k,v in values.items()})

def compare_heights():
    folder = root / 'height_sensitivity/inputs'
    labels = [row['DLC'].lower().removeprefix('dlc') for row in table(folder / 'cache_case_weights.csv')]
    require(len(labels) == 342, 'History count')
    def counts(code):
        a = np.fromfile(folder / f'cycles{code}.bin', dtype='<f8').reshape(-1, 4)
        idx = a[:,3]
        require(np.isfinite(a).all() and idx.min() == 1 and idx.max() == 342 and np.all(idx == np.floor(idx)), 'History identifiers')
        return np.bincount(idx.astype(int), minlength=343)[1:]
    first, second = counts(115), counts(117)
    expected = table(tables / 'FigS04_row_counts.csv')
    require(len(expected) == len(set(labels)) == 7, 'DLC count')
    require(set(labels) == {r['dlc'] for r in expected}, 'DLC labels')
    for row in expected:
        pos = np.array(labels) == row['dlc']
        result = [pos.sum(), first[pos].sum(), second[pos].sum(), (second[pos]-first[pos]).sum()]
        require(result == [int(row[k]) for k in ('histories','rows_115','rows_117','change')], 'DLC row count')
    return dict(histories=len(labels), rows_at_115=int(first.sum()), rows_at_117=int(second.sum()))

def main():
    ranges, weights = inputs()
    results = {'height_counts':compare_heights()}
    for spot in ('TC1-18','TC2-18'):
        results[spot] = compare_scales(spot, ranges, weights)
        results[spot]['maximum_total_difference'] = compare_totals(spot, ranges, weights)
    print(json.dumps(results, indent=2, allow_nan=False))

if __name__ == '__main__':
    main()
