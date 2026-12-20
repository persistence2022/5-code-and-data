from pathlib import Path
import csv, json, numpy as np, math, hashlib, datetime, sys, argparse
sys.stdout.reconfigure(encoding='utf-8')
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ap = argparse.ArgumentParser(description='Recompute nearby-height results from per-case cycles with portable paths.')
ap.add_argument('--output', required=True, type=Path)
ap.add_argument('--cycles', type=Path, help='Optional fresh MATLAB raw-recount output directory.')
args = ap.parse_args()
OUT = args.output.resolve()
assert not OUT.exists(), 'Use a fresh output directory'
OUT.mkdir(parents=True)
INPUT = args.cycles.resolve() if args.cycles else HERE / 'inputs'
protocol = {'recorded_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'known_information': 'Recomputes the reported paired results from the supplied per-case cycle arrays.', 'criterion': 'Preserve the original 1e-10 normalized damage tolerance; require all 12 signs/controls unchanged; all 19 CSV fields agree within 1e-10 absolute for percentage fields and 1e-10 relative for damage fields.', 'scope': 'Independent direct FAT90 integration from supplied per-case cycles, not a simulation or FE rerun.'}
(OUT / 'verification_protocol.json').write_text(json.dumps(protocol, indent=2), encoding='utf-8')

def readcsv(p):
    return list(csv.DictReader(p.open(encoding='utf-8-sig', newline='')))

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
assert not (OUT / 'summary.json').exists(), 'Preserve completed sensitivity.'
ex = json.loads((HERE / 'inputs' / 'export_metadata.json').read_text(encoding='utf-8'))
src = json.loads((ROOT / 'data' / 'source_metadata.json').read_text(encoding='utf-8'))
original = ROOT / 'data' / 'derived_provenance'
wt = readcsv(original / 'case_weight_alignment.csv')
wc = readcsv(HERE / 'inputs' / 'cache_case_weights.csv')
assert len(wt) == len(wc) == 342
assert [r['data_hash'] for r in wt] == [r['data_hash'] for r in wc]
w = np.array([float(r['weight_total']) for r in wt])
w2 = np.array([float(r['weight_total']) for r in wc])
assert np.array_equal(w, w2)
w = w / math.fsum(w)
cy = {}
for height in ('115', '117'):
    a = np.fromfile(INPUT / f'cycles{height}.bin', dtype='<f8').reshape(-1, 4)
    assert len(a) == ex['rows' + height] and np.isfinite(a).all()
    ids = a[:, 3].astype(np.int64) - 1
    assert np.array_equal(ids + 1, a[:, 3]) and ids.min() == 0 and (ids.max() == 341)
    assert np.all(a[:, 0] <= a[:, 1]) and np.all(a[:, 2] > 0)
    cy[height] = np.column_stack((a[:, :2], a[:, 2] * w[ids]))
assert len(cy['115']) == 181009
shape = json.loads((ROOT / 'data' / 'original_cycles_shape.json').read_text(encoding='utf-8'))
reference = np.fromfile(ROOT / 'data' / 'original_cycles.bin', dtype='<f8').reshape(shape)
assert reference.shape == cy['115'].shape
assert np.array_equal(reference[:, :2], cy['115'][:, :2]), '11.5m endpoints differ from formal original cycle source'
weight_diff = float(np.max(np.abs(reference[:, 2] - cy['115'][:, 2])))
assert weight_diff <= 1e-13 * max(1, float(np.max(reference[:, 2])))
idx = [int(i) - 1 for i in ex['pre_indices']]
assert len(idx) == 12
curve = []
for i in idx:
    c = ex['curves'][i]
    s = src['curves'][i]
    assert c['name'] == s['name']
    assert np.array_equal(np.array(c['x']), np.array(s['x'])) and np.array_equal(np.array(c['y']), np.array(s['y']))
    assert float(c['stressFactor']) == float(s['stressFactor'])
    x = np.asarray(c['x'], float)
    raw = np.asarray(c['y'], float)
    y = raw * np.sign(raw[-1] - raw[0]) * float(c['stressFactor'])
    assert np.all(np.diff(x) > 0) and np.all(np.diff(y) >= 0)
    curve.append(dict(name=c['name'], hotspot=c['hotspot'], beta=float(c['preload']), x=x, y=y, cache_index=i))
rk = 90 * 0.2 ** (1 / 3)

def damage(c, h):
    a = cy[h]
    assert a[:, 0].min() >= c['x'][0] and a[:, 1].max() <= c['x'][-1]
    r = np.interp(a[:, 1], c['x'], c['y']) - np.interp(a[:, 0], c['x'], c['y'])
    assert np.all(r >= 0)
    f = np.where(r >= rk, (r / 90) ** 3 / 2000000.0, (r / rk) ** 5 / 10000000.0)
    return math.fsum((a[:, 2] * f).tolist())
d115 = [damage(c, '115') for c in curve]
cached = np.asarray(ex['cached_normalized_damage'], float).ravel()
gate = [abs(v - cached[c['cache_index']]) / cached[c['cache_index']] for c, v in zip(curve, d115)]
assert max(gate) <= 1e-10, 'Original cache/current baseline gate failed'
formal = readcsv(ROOT / 'results' / 'preload_analysis' / 'query_results.csv')
for r in formal:
    for key in ('A', 'B'):
        ci = next((i for i, c in enumerate(curve) if c['hotspot'] == r['hotspot'] and c['beta'] == float(r['beta_' + key])))
        assert abs(d115[ci] - float(r['direct_' + key])) / (d115[ci] + float(r['direct_' + key])) <= 1e-10
(OUT / 'gate115.json').write_text(json.dumps({'passed': True, 'all12_verified_before117': True, 'max_relative_original_cache_difference': max(gate), 'max_cycle_weight_difference': weight_diff, 'source_curve_x_y_stressfactor_all_equal': True, 'all182_formal_reference_values_checked': True}, indent=2), encoding='utf-8')
d117 = [damage(c, '117') for c in curve]
cached_h = np.asarray(ex['cached_height_relative_change'], float).ravel()
rows = []
cache117 = []
for i, c in enumerate(curve):
    j = next((j for j, b in enumerate(curve) if b['hotspot'] == c['hotspot'] and b['beta'] == 1))
    da, db = (d115[i], d115[j])
    aa, bb = (d117[i], d117[j])
    diff = da - db
    alt = aa - bb
    cache117.append(abs(aa - cached[c['cache_index']] * (1 + cached_h[c['cache_index']])) / aa)
    sign115 = int(np.sign(diff))
    sign117 = int(np.sign(alt))
    rows.append(dict(query=c['name'], hotspot=c['hotspot'], beta_A=c['beta'], beta_B=1, damage115_A=da, damage115_B=db, damage117_A=aa, damage117_B=bb, individual_height_change_A_pct=100 * (aa / da - 1), individual_height_change_B_pct=100 * (bb / db - 1), difference115=diff, difference117=alt, paired_change115_pct=100 * diff / db, paired_change117_pct=100 * alt / bb, paired_change_shift_percentage_points=100 * alt / bb - 100 * diff / db, sign115=sign115, sign117=sign117, sign_stable=sign115 == sign117, identity_control=c['beta'] == 1))
assert max(cache117) <= 1e-10
with (OUT / 'preload_pair_sensitivity.csv').open('w', encoding='utf-8-sig', newline='') as f:
    wcsv = csv.DictWriter(f, fieldnames=list(rows[0]))
    wcsv.writeheader()
    wcsv.writerows(rows)
inputs = [original / 'case_weight_alignment.csv', ROOT / 'data' / 'source_metadata.json', ROOT / 'data' / 'original_cycles.bin', ROOT / 'data' / 'original_cycles_shape.json', ROOT / 'results' / 'preload_analysis' / 'query_results.csv', Path(__file__), INPUT / 'cycles115.bin', INPUT / 'cycles117.bin', HERE / 'inputs' / 'export_metadata.json']
summary = {'completed_beijing': datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(), 'queries': 12, 'nontrivial_pairs': 10, 'identity_controls': 2, 'cycle_rows115': len(cy['115']), 'cycle_rows117': len(cy['117']), 'mass115': math.fsum(cy['115'][:, 2]), 'mass117': math.fsum(cy['117'][:, 2]), 'all_source_case_hashes_weights_and_curves_verified': True, 'gate115_passed': True, 'max_relative_115_vs_original_cache': max(gate), 'max_relative_117_vs_cached_height_control': max(cache117), 'sign_stable_all': all((r['sign_stable'] for r in rows)), 'max_paired_change_shift_percentage_points': max((abs(r['paired_change_shift_percentage_points']) for r in rows)), 'all_numerical_checks_passed': True, 'method': 'Portable retained-cycle direct integration: NumPy interp, the unchanged FAT90 formula and math.fsum. Reference damages enter comparisons after direct evaluation. Cycle input origin is recorded by exact path and hash.', 'scope': 'The 11.7m measure follows interpolation before rainflow counting. This calculation uses supplied cycles or the output of recount_height_cycles.', 'inputs': [{'path': str(p), 'sha256': sha(p)} for p in inputs]}
(OUT / 'summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(summary, ensure_ascii=False, indent=2))
comparison = []
for ref in [HERE / 'reference/preload_pair_sensitivity.csv', ROOT / 'figures/data/FigS04_height_sensitivity_data.csv', ROOT / 'data/publication_tables/Table_S8_height_sensitivity.csv']:
    rr = readcsv(ref)
    assert len(rr) == len(rows) == 12
    for a, b in zip(rows, rr):
        for k, v in a.items():
            if isinstance(v, (bool, str)):
                ok = str(v) == str(b[k])
                error = 0.0 if ok else None
            else:
                val = float(b[k])
                error = abs(float(v) - val)
                tol = 1e-10 if 'pct' in k or 'percentage_points' in k else 1e-10 * max(abs(float(v)), abs(val), 1e-300)
                ok = error <= tol
            comparison.append({'reference': str(ref.relative_to(ROOT)), 'query': a['query'], 'field': k, 'passed': bool(ok), 'absolute_error': error})
            assert ok, (ref, k, v, b[k])
with (OUT / 'complete_source_comparison.csv').open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=comparison[0])
    w.writeheader()
    w.writerows(comparison)
summary.update(comparison_cells=len(comparison), comparison_all_passed=True, actual_python=sys.version, actual_numpy=np.__version__)
(OUT / 'summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
