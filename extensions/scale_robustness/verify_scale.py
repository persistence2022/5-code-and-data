from pathlib import Path
import numpy as np
import math, json, csv, sys, hashlib, datetime
X = Path(__file__).resolve().parent
P = X.parents[1]
out = X / 'results' / (sys.argv[1] if len(sys.argv) > 1 else 'scale_sensitivity')
meta = json.loads((P / 'data/source_metadata.json').read_text(encoding='utf8'))
shape = json.loads((P / 'data/original_cycles_shape.json').read_text(encoding='utf-8'))
cy = np.fromfile(P / 'data/original_cycles.bin', dtype='<f8').reshape(shape)
rk = 90 * 0.2 ** (1 / 3)
rs = []
for i in meta['pre']:
    c = meta['curves'][i - 1]
    xx = np.array(c['x'])
    yy = np.array(c['y']) * np.sign(c['y'][-1] - c['y'][0]) * c['stressFactor']
    rs.append(np.interp(cy[:, 1], xx, yy) - np.interp(cy[:, 0], xx, yy))
cache = {}

def d(i, a):
    key = (i, a)
    if key not in cache:
        r = rs[i - 1] * a
        v = np.where(r < rk, (r / rk) ** 5 / 10000000.0, (r / 90) ** 3 / 2000000.0) * cy[:, 2]
        cache[key] = math.fsum(v)
    return cache[key]

def read(name):
    with (out / name).open(newline='', encoding='utf8') as f:
        return list(csv.DictReader(f))
margins = read('scale_margins.csv')
grid = read('scale_grid.csv')
by = {int(r['pair_id']): r for r in margins}
maxerr = 0.0
records = []
brackets = []
for g in grid:
    m = by[int(g['pair_id'])]
    a, b = (int(m['A_index']), int(m['B_index']))
    e = float(g['epsilon'])
    lo = d(a, 1 - e) - d(b, 1 + e)
    hi = d(a, 1 + e) - d(b, 1 - e)
    den = d(b, 1)
    err = max(abs(lo - float(g['lower'])), abs(hi - float(g['upper']))) / den
    maxerr = max(maxerr, err)
    records.append(dict(pair_id=m['pair_id'], epsilon=e, lower=lo, upper=hi, normalized_discrepancy=err, sign_equal=int((lo > 0 or hi < 0) == bool(int(g['resolved'])))))
for m in margins:
    a, b = (int(m['A_index']), int(m['B_index']))
    sg = int(m['sign'])
    l, h = (float(m['epsilon_lower']), float(m['epsilon_upper']))
    if sg < 0:
        a, b = (b, a)
    fl = d(a, 1 - l) - d(b, 1 + l)
    fh = d(a, 1 - h) - d(b, 1 + h)
    brackets.append(dict(pair_id=m['pair_id'], epsilon_lower=l, epsilon_upper=h, boundary_lower=fl, boundary_upper=fh, bracket_verified=int(fl > 0 and fh <= 0)))
dest = out / 'independent_python'
dest.mkdir(exist_ok=True)
for name, rr in [('grid_verification.csv', records), ('bracket_verification.csv', brackets)]:
    with (dest / name).open('w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=rr[0].keys())
        w.writeheader()
        w.writerows(rr)
summary = dict(executed=datetime.datetime.now().astimezone().isoformat(), python=sys.version, numpy=np.__version__, grid_rows=len(records), margin_brackets=len(brackets), maximum_normalized_discrepancy=maxerr, tolerance=1e-10, all_grid_signs_agree=all((r['sign_equal'] for r in records)), all_root_brackets_verified=all((r['bracket_verified'] for r in brackets)), method='Full-row independent interpolation, independently evaluated 3/5 law, math.fsum; no cumulative sums or MATLAB evaluator', source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
summary['passed'] = maxerr <= 1e-10 and summary['all_grid_signs_agree'] and summary['all_root_brackets_verified']
(dest / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf8')
print(json.dumps(summary, indent=2))
assert summary['passed']
