from pathlib import Path
import argparse, csv, json, hashlib, datetime, sys
import numpy as np
P = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('--output', type=Path, required=True)
a = p.parse_args()
out = a.output.resolve()
assert not out.exists(), 'Choose a fresh output directory.'
assert out != P and P / 'data' not in out.parents, 'Do not write into supplied input data.'
out.mkdir(parents=True)
read = lambda path: list(csv.DictReader(path.open(encoding='utf-8-sig', newline='')))
sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
qc = read(P / 'external_preprocessing/provenance/frozen_ehb_conditions_units_qc.csv')

def pava(y, w):
    vals = []
    weights = []
    counts = []
    for yi, wi in zip(y, w):
        vals.append(float(yi))
        weights.append(float(wi))
        counts.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            wn = weights[-2] + weights[-1]
            yn = (vals[-2] * weights[-2] + vals[-1] * weights[-1]) / wn
            cn = counts[-2] + counts[-1]
            vals[-2:] = [yn]
            weights[-2:] = [wn]
            counts[-2:] = [cn]
    return np.repeat(vals, counts)
fits = []
stats = []
for q in qc:
    if q['parameter_group'] in ['demb66', 'demb106']:
        continue
    sid = q['sample_id']
    src = P / 'data/external/ehb' / f'{sid}.csv'
    assert sha(src) == q['source_sha256']
    rows = read(P / 'data/external/ehb_extracted' / f'{sid}.csv')
    peakrow = int(q['first_global_load_peak_source_row'])
    selected = [r for r in rows if int(r['source_row']) <= peakrow]
    x = np.array([float(r['loaded_end_Pot1_mm']) for r in selected])
    y = np.array([float(r['load_kN']) for r in selected])
    ok = np.isfinite(x) & np.isfinite(y) & (x >= 0)
    xx = x[ok]
    yy = y[ok]
    order = np.argsort(xx, kind='stable')
    xx = xx[order]
    yy = yy[order]
    ux, idx, n = np.unique(xx, return_index=True, return_counts=True)
    uy = np.add.reduceat(yy, idx) / n
    py = pava(uy, n)
    assert len(ux) > 2 and ux[0] == 0 and np.all(np.diff(py) >= 0)
    knot = {}
    for nk in [33, 65]:
        kx = np.linspace(ux[0], ux[-1], nk)
        ky = np.interp(kx, ux, py)
        knot[str(nk)] = dict(x_mm=kx.tolist(), P_kN=ky.tolist())
    pred = np.interp(xx, knot['33']['x_mm'], knot['33']['P_kN'])
    res = pred - yy
    fits.append(dict(sample_id=sid, group=q['parameter_group'], replicate=int(q['replicate_id']), knots=knot, source_sha256=q['source_sha256'], domain_max_mm=float(ux[-1])))
    stats.append(dict(sample_id=sid, source_rows=len(rows), prefix_rows=len(selected), eligible_prefix_rows=int(ok.sum()), fit_rmse_kN=float(np.sqrt(np.mean(res ** 2))), fit_max_abs_kN=float(np.max(abs(res))), fit_rmse_fraction_peak=float(np.sqrt(np.mean(res ** 2)) / float(q['peak_load_source_value']))))
result = dict(curves=fits, protocol_sha256=sha(P / 'config/external_protocol.json'))
reference = json.loads((P / 'data/external/ehb_monotone_models.json').read_text(encoding='utf-8-sig'))
assert len(fits) == 24 and len({r['group'] for r in fits}) == 12
maximum = 0.0
for new, old in zip(fits, reference['curves']):
    assert new['sample_id'] == old['sample_id'] and new['source_sha256'] == old['source_sha256']
    maximum = max(maximum, abs(new['domain_max_mm'] - old['domain_max_mm']))
    for nk in ['33', '65']:
        for field in ['x_mm', 'P_kN']:
            maximum = max(maximum, float(np.max(np.abs(np.array(new['knots'][nk][field]) - old['knots'][nk][field]))))
assert maximum <= 1e-12 and result['protocol_sha256'] == reference['protocol_sha256']
(out / 'ehb_monotone_models.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
with (out / 'preprocessing_summary.csv').open('w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(stats[0]))
    w.writeheader()
    w.writerows(stats)
summary = dict(completed=datetime.datetime.now().astimezone().isoformat(), python=sys.version, numpy=np.__version__, curves=24, groups=12, maximum_numeric_difference=maximum, tolerance=1e-12, criterion_basis='Fixed preprocessing with a maximum absolute difference tolerance of 1e-12.', model_json_byte_identical=(out / 'ehb_monotone_models.json').read_bytes() == (P / 'data/external/ehb_monotone_models.json').read_bytes(), passed=True, source_scope='Row-indexed source extractions and recorded quality-control criteria.')
(out / 'verification.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
print(json.dumps(summary, indent=2))
