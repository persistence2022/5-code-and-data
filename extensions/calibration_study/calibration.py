import argparse
import csv
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csr_matrix


def read_data(folder):
    metadata = json.loads((folder / 'source_metadata.json').read_text('utf-8-sig'))
    curves = [metadata['curves'][j - 1] for j in metadata['pre']]
    x = np.array(curves[0]['x'])
    c = curves[0]['stressFactor']
    assert all(np.array_equal(q['x'], x) and q['stressFactor'] == c for q in curves)
    maps = {(q['hotspot'], float(q['preload'])): np.array(q['y']) for q in curves}
    u, v, w = np.fromfile(folder / 'original_cycles.bin', '<f8').reshape(-1, 3).T
    assert len(w) == 181009 and np.all(w >= 0) and np.all(u <= v)
    assert x[0] <= min(u.min(), -v.max()) and max(v.max(), -u.min()) <= x[-1]
    assert len(maps) == 12 and np.all(np.diff(x) > 0)
    assert all(np.min(-np.diff(y)) > 4.0 for y in maps.values())
    return x, c, maps, u, v, w


def interpolation(x, values):
    i = (np.searchsorted(x, values) - 1).clip(0, len(x) - 2)
    t = (values - x[i]) / (x[i + 1] - x[i])
    rows = np.tile(np.arange(len(values)), 2)
    return csr_matrix((np.r_[1 - t, t], (rows, np.r_[i, i + 1])),
                      shape=(len(values), len(x)))


def terms(r, w):
    z = np.maximum(r, 0.0)
    return w * 1.e-7 * (z * z * z) * np.minimum(z * z, 1.0)


def damage(r, w):
    return terms(r, w).sum()


def first_tie(a, b, w):
    hi, lo = sorted([a, b], key=lambda r: damage(r, w), reverse=True)

    def gap(e):
        return damage((1 - e) * hi, w) - damage((1 + e) * lo, w)

    return brentq(gap, 0.0, 0.1, xtol=1.e-15)


def bracket(gap):
    left, right = 0., 2.
    assert gap(left) > 0 and gap(right) < 0
    for _ in range(32):
        mid = (left + right) / 2
        if gap(mid) > 0:
            left = mid
        else:
            right = mid
    return left, right


def constrained_radius(H, w, a, b, free, direct):
    hi, lo = sorted([a, b], key=lambda y: damage(H @ y, w), reverse=True)
    rh, rl = H @ hi, H @ lo
    A = H @ csr_matrix(free)
    row_norm = np.asarray(abs(A).sum(axis=1)).ravel()

    def direction(r):
        return np.sign(A.T @ (w * np.where(r < 1, 5 * r**4, 3 * r**2)))

    def lower_gap(q):
        return damage(rh - q * row_norm, w) - damage(rl + q * row_norm, w)

    sh, sl = direction(rh), direction(rl)
    dh, dl = A @ sh, A @ sl

    def path_gap(q):
        return damage(rh - q * dh, w) - damage(rl + q * dl, w)

    safe = bracket(lower_gap)[0] - 1.e-9
    witness = bracket(path_gap)[1] + 1.e-9
    assert 0 < safe <= witness <= 2 and lower_gap(safe) > 0
    yh, yl = hi - witness * (free @ sh), lo + witness * (free @ sl)
    assert np.all(np.diff(yh) < 0) and np.all(np.diff(yl) < 0)
    assert damage(direct(yh), w) < damage(direct(yl), w)
    return safe, witness


def uniform_damage(r, w):
    order = np.argsort(r)
    ranges, weights = r[order], w[order] * 1.e-7
    fifth = np.r_[0., np.cumsum(weights * ranges**5)]
    third = np.r_[np.cumsum((weights * ranges**3)[::-1])[::-1], 0.]

    def evaluate(rank):
        scale = .999 + .002 * rank
        k = np.searchsorted(ranges, 1 / scale)
        return fifth[k] * scale**5 + third[k] * scale**3

    for x in [0., .03, .5, .97, 1.]:
        assert abs(evaluate(x) / damage((.999 + .002 * x) * r, w) - 1.) < 2.e-12
    return evaluate


def shifts(nominal, half, w):
    d_nom, d_half = uniform_damage(nominal, w), uniform_damage(half, w)
    assert d_nom(.5) > d_half(.5)
    n = 10000
    i = np.arange(n)
    for move in [300, -300]:
        j = (i + move) % n
        lower = (d_nom(i / n) - d_half((j + 1) / n)) / d_nom(.5)
        upper = (d_nom((i + 1) / n) - d_half(j / n)) / d_nom(.5)
        assert np.all(lower <= upper) and np.all((lower > 0) | (upper < 0))
        gap = np.min(np.minimum(abs(lower), abs(upper)))
        a = abs(move / n)
        count = np.count_nonzero(upper < 0)
        yield ['TC2-18', .1, move / n, 1 - 6 * a * (1 - a), n, count, 100 * count / n, gap]


def write(folder, name, keys, rows):
    with (folder / (name + '.csv')).open('x', encoding='utf-8', newline='') as fp:
        writer = csv.writer(fp, lineterminator='\n')
        writer.writerow(keys.split())
        writer.writerows(rows)


def main(data, out):
    x, c, maps, u, v, w = read_data(data)
    force = np.rint(x / 168.3).astype(int)
    assert np.max(np.abs(x - force * 168.3)) < 1.e-6
    assert np.array_equal(force, np.arange(-3000, 3001, 200))
    factor = c / (90 * .2**(1 / 3))
    H = (interpolation(x, u) - interpolation(x, v)) * factor

    def direct(y):
        return (np.interp(u, x, y) - np.interp(v, x, y)) * factor

    def reflected(y):
        return (np.interp(-v, x, y) - np.interp(-u, x, y)) * factor

    def change(a, b):
        return 100 * (damage(a, w) / damage(b, w) - 1.)

    direct_damage, reflected_damage = {}, {}
    negatives, directions, decisions, radii, single = [], [], [], [], []
    for key, y in maps.items():
        r = direct(y)
        assert np.max(abs(H @ y - r)) < 1.e-12 and np.min(r) >= 0
        direct_damage[key] = damage(r, w)
        reflected_damage[key] = damage(reflected(y), w)
        mask = (np.interp(u, x, y) < 0) & (np.interp(v, x, y) < 0)
        fraction = terms(r, w)[mask].sum() / direct_damage[key]
        negatives.append([*key, len(w), np.count_nonzero(mask), 100 * fraction])

    for weld in ['TC1-18', 'TC2-18']:
        keys = sorted((key for key in maps if key[0] == weld), reverse=True)
        for key_b, key_a in combinations(keys, 2):
            for threshold in [-.5, 0., .5]:
                def sign(d):
                    return int(np.sign(d[key_a] - (1 + threshold / 100) * d[key_b]))
                s, t = sign(direct_damage), sign(reflected_damage)
                decisions.append([weld, key_a[1], key_b[1], threshold, s, t, int(s != t)])

        a, b = maps[weld, .5], maps[weld, 1.]
        for direction, evaluate in [(1, direct), (-1, reflected)]:
            ra, rb = evaluate(a), evaluate(b)
            step = force == direction * 600
            directions.append([weld, direction, a[step].item(), b[step].item(),
                               change(ra, rb), 100 * first_tie(ra, rb, w)])

        sign_a = 1 if weld == 'TC1-18' else -1
        q = .2 * sign_a
        a1, b1 = a + q * (force == 800), b - q * (force == 800)
        assert np.all(np.diff(a1) < 0) and np.all(np.diff(b1) < 0)
        single.append([weld, 800, q, -q, change(direct(a), direct(b)),
                       change(direct(a1), direct(b1))])

        for mode, selected in [('free', []), ('increments', [200, 400, 600]),
                               ('exact', [200, 400, 600]), ('exact', [200, 400, 600, 800])]:
            fixed = np.isin(force, selected)
            free = np.eye(len(x))[:, ~fixed]
            if mode == 'increments':
                free = np.column_stack([free, fixed.astype(float)])
            bounds = constrained_radius(H, w, a, b, free, direct)
            radii.append([weld, mode, ' '.join(map(str, selected)), *bounds])

    equal = list(shifts(direct(maps['TC2-18', 1.]), direct(maps['TC2-18', .5]), w))
    assert len(decisions) == 90 and len(radii) == 8
    out.mkdir(parents=True, exist_ok=True)
    write(out, 'constrained_radii', 'weld constraint force_nodes_kN safe_MPa witness_MPa', radii)
    write(out, 'single_node', 'weld force_kN half_delta_MPa nominal_delta_MPa '
          'baseline_change_pct perturbed_change_pct', single)
    write(out, 'equal_correlation', 'weld scale_amplitude_pct rank_shift pearson_rho '
          'intervals loss_intervals loss_pct min_separation_over_nominal', equal)
    write(out, 'negative_endpoints', 'weld beta total_rows both_negative_rows '
          'both_negative_damage_pct', negatives)
    write(out, 'direction', 'weld moment_sign half_at_600_MPa nominal_at_600_MPa '
          'change_pct first_tie_pct', directions)
    write(out, 'direction_decisions', 'weld beta_A beta_B threshold_pct '
          'direct_sign reflected_sign changed', decisions)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parents[2] / 'data')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    main(args.data, args.out)

