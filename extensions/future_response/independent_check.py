import argparse, csv, hashlib, json, pathlib, sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
p = argparse.ArgumentParser()
p.add_argument('run_id')
a = p.parse_args()
ext = pathlib.Path(__file__).resolve().parent
root = ext.parents[1]
out = ext / 'results' / a.run_id
dest = out / 'independent_python'
dest.mkdir(exist_ok=False)
cfg = json.loads((out / 'config_snapshot.json').read_text(encoding='utf-8'))
meta = json.loads((root / 'data/source_metadata.json').read_text(encoding='utf-8'))
shape = json.loads((root / 'data/original_cycles_shape.json').read_text(encoding='utf-8'))
cy = np.fromfile(root / 'data/original_cycles.bin', dtype='<f8').reshape(shape)
suite = json.loads((out / 'response_suite.json').read_text(encoding='utf-8'))
points = list(csv.DictReader((out / 'point_results.csv').open()))
queries = list(csv.DictReader((out / 'query_results.csv').open()))
q = np.loadtxt(out / 'rebuilt_finite_rule.csv', delimiter=',')
k2 = np.loadtxt(out / 'fixed_K2.csv', delimiter=',')

def damage(x, y, rows):
    r = np.interp(rows[:, 1], x, y) - np.interp(rows[:, 0], x, y)
    knee = 90 * 0.2 ** (1 / 3)
    f = np.where(r < knee, (r / knee) ** 5 / 10000000.0, (r / 90) ** 3 / 2000000.0)
    return float(np.dot(rows[:, 2], f))
original = [meta['curves'][i - 1] for i in meta['pre']]
comparison = []
direct = {}
max_curve = 0
for case, row in zip(suite, points):
    h = case['hotspot']
    name = case['scenario']
    s = cfg['scenario_names'].index(name)
    b = next((c for c in original if c['hotspot'] == h and c['preload'] == cfg['reference_beta']))
    bx = np.array(b['x'])
    by = np.array(b['y'])
    by = by * np.sign(by[-1] - by[0]) * b['stressFactor']
    R = bx[-1] - bx[0]
    xx = bx + cfg['shift_delta'][s] * R * np.sin(np.pi * (bx - bx[0]) / R)
    xx[[0, -1]] = bx[[0, -1]]
    yy = by.copy()
    kap = cfg['stiffness_kappa'][s]
    if kap != 1:
        new = np.unique(np.r_[xx, bx[0] + R * np.array(cfg['local_stiffness_interval'])])
        yv = np.interp(new, xx, yy)
        sl = np.diff(yv) / np.diff(new)
        mid = (new[:-1] + new[1:]) / 2
        sel = (mid > bx[0] + R * cfg['local_stiffness_interval'][0]) & (mid < bx[0] + R * cfg['local_stiffness_interval'][1])
        sl[sel] *= kap
        yy = np.r_[yv[0], yv[0] + np.cumsum(sl * np.diff(new))]
        xx = new
    yy += cfg['offset_fraction_of_stress_span'][s] * (by[-1] - by[0])
    max_curve = max(max_curve, float(np.max(np.abs(xx - np.array(case['A']['x'])))) / R, float(np.max(np.abs(yy - np.array(case['A']['y'])))) / (by[-1] - by[0]))
    assert np.all(np.diff(xx) > 0) and np.all(np.diff(yy) >= 0)
    da = damage(xx, yy, cy)
    db = damage(bx, by, cy)
    ka = damage(xx, yy, k2)
    kb = damage(bx, by, k2)
    ra = damage(xx, yy, q)
    rb = damage(bx, by, q)
    error = max(abs(da - float(row['direct_A'])) / da, abs(db - float(row['direct_B'])) / db, abs(ka - float(row['fixed_K2_A'])) / da, abs(ra - float(row['rebuilt_A'])) / da)
    comparison.append(dict(case_id=case['id'], python_direct_A=da, python_direct_B=db, python_change_pct=100 * (da - db) / db, python_K2_contrast_error_pp=100 * (ka - kb - (da - db)) / db, python_rebuilt_contrast_error_pp=100 * (ra - rb - (da - db)) / db, max_matlab_relative_discrepancy=error))
    direct[case['id']] = (da, db)
max_contain = 0
wrong = 0
counts = {}
for r in queries:
    da, db = direct[r['case_id']]
    h = da - (1 + float(r['threshold_pct']) / 100) * db
    lo = float(r['lower'])
    hi = float(r['upper'])
    max_contain = max(max_contain, max(lo - h, h - hi, 0) / (da + db))
    resolved = lo > 0 or hi < 0
    if abs(h) > 1e-10 * db and resolved and ((lo > 0) != (h > 0)):
        wrong += 1
    key = f"{r['builder']}_{r['cells']}"
    cc = counts.setdefault(key, dict(total=0, new_total=0, new_resolved=0, controls=0))
    cc['total'] += 1
    if r['is_control'] in ('1', 'true'):
        cc['controls'] += 1
    else:
        cc['new_total'] += 1
        cc['new_resolved'] += int(resolved)
manifest = json.loads((out / 'input_code_manifest.json').read_text(encoding='utf-8'))
hashes = all((hashlib.sha256((root / r['path']).read_bytes()).hexdigest() == r['sha256'] for r in manifest if not r['path'].startswith('extensions/')))
max_error = max((c['max_matlab_relative_discrepancy'] for c in comparison))
summary = dict(passed=max_error < 1e-10 and max_contain < 1e-10 and (max_curve < 1e-10) and (wrong == 0) and hashes, python=sys.version, numpy=np.__version__, rows=len(cy), pairs=len(suite), query_records=len(queries), max_matlab_relative_discrepancy=max_error, max_independent_curve_relative_discrepancy=max_curve, max_containment_violation_normalized=max_contain, wrong_resolved_signs=wrong, original_input_and_solver_hashes_match=hashes, counts=counts, implementation='Independent NumPy construction plus endpoint interpolation and damage powers; no production MATLAB helper called.')
with (dest / 'direct_comparison.csv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=comparison[0].keys())
    w.writeheader()
    w.writerows(comparison)
(dest / 'summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
assert summary['passed']
