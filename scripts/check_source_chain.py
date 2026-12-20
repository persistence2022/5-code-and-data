from pathlib import Path
import csv
import hashlib
import itertools
import json
import math
import sys
import numpy as np
import openpyxl
from scipy.optimize import isotonic_regression

root = Path(__file__).resolve().parents[1]
data = root / 'data'
raw = data / 'source_originals'
derived = data / 'derived_provenance'

def records(p):
    with p.open(encoding='utf-8-sig', newline='') as h:
        return list(csv.DictReader(h))

def load(p):
    return json.loads(p.read_text('utf-8-sig'))

def sha(p):
    with p.open('rb') as h:
        return hashlib.file_digest(h, 'sha256').hexdigest()

def close(a,b,rtol=32*np.finfo(float).eps):
    x,y = np.asarray(a,float),np.asarray(b,float)
    assert x.shape == y.shape
    assert np.all(np.abs(x-y) <= rtol*np.maximum(1,np.abs(y)))

def sources():
    register = records(raw/'source_manifest.csv')
    assert len(register)==len({r['path'] for r in register})==347
    hist = {}
    for r in register:
        p = raw/r['path']
        assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'], p.name
        if r['numeric_records_sha256']:
            lines = p.read_bytes().splitlines()
            assert lines[0].strip().decode('utf-8-sig')==p.name
            key = hashlib.sha256(b'\n'.join(lines[4:])).hexdigest()
            assert key==r['numeric_records_sha256']
            hist[key]=(p.name,len(lines)-4)
    cases=records(derived/'case_weight_alignment.csv')
    assert len(hist)==len(cases)==342
    for r in cases:
        assert hist[r['data_hash']]==(r['original'],int(r['n_rows']))
    print('source files, unique histories, time rows',len(register),len(hist),sum(v[1] for v in hist.values()),flush=True)
    return cases

def maps(cases,folder):
    reg=load(data/'source_metadata.json')
    records_pre=load(derived/'preload_curve_source_map.json')
    wb=openpyxl.load_workbook(raw/Path(records_pre[0]['file'].replace('\\','/')),read_only=True,data_only=True)
    pts=records(derived/'preload_curve_points.csv')
    m=records(raw/'MY_construction_maps.csv')
    assert len(pts)==372 and len(m)==186
    assert len(records_pre)==len(reg['pre'])==12 and len(reg['my'])==6
    for j,idx in enumerate(reg['my']):
        r=reg['curves'][idx-1]
        block=m[31*j:31*(j+1)]
        assert r['family']=='MY' and [int(z['row']) for z in block]==list(range(2,33))
        assert len({z['sheet'] for z in block})==1 and all(z['column_B'].startswith(r['hotspot']) for z in block)
        close([float(z['abscissa'])*{'MY':1,'FX':168.3}[z['axis_A']] for z in block],r['x'])
        close([z['stress_MPa'] for z in block],r['y'])
    rawrows=np.fromfile(folder/'cycles115.bin',dtype='<f8').reshape(-1,4)
    rows=np.fromfile(data/'original_cycles.bin',dtype='<f8').reshape(-1,3)
    assert len(rows)==len(rawrows)==181009 and np.array_equal(rows[:,:2],rawrows[:,:2])
    i=rawrows[:,3].astype(int)-1
    assert np.array_equal(i+1,rawrows[:,3]) and set(i)==set(range(342))
    rho=np.array([float(r['weight_total']) for r in cases])
    weights=rawrows[:,2]*rho[i]/math.fsum(rho)
    mass_err=math.fsum(abs(weights-rows[:,2]))/math.fsum(weights)
    assert mass_err<=1e-12
    ref=records(root/'results/damage_attribution/response_diagnostics.csv')
    err=0.
    for j,idx in enumerate(reg['pre']):
        r=reg['curves'][idx-1]
        src=records_pre[j]
        assert r['name']=='PRELOAD::'+src['name'] and r['hotspot']==src['hotspot'] and r['preload']==src['preload']
        assert src['source_x_multiplier']==168.3
        tab=wb[src['sheet']]
        x,y=(np.asarray([row[0].value for row in tab[loc]],float) for loc in ['A2:A32',src['source_y_range']])
        x*=168.3
        close(x,r['x'])
        close(y,r['y'])
        xy=np.stack([x,y],axis=1)
        close(xy,src['points'])
        close(xy,[[t['x'],t['y']]for t in pts if t['name']==src['name']])
        rng=np.abs(np.diff(np.interp(rawrows[:,:2],x,y),axis=1)[:,0])*r['stressFactor']
        val=math.fsum(weights*np.minimum((rng/90)**3/2e6,(rng/(90*0.2**(1/3)))**5/1e7))
        d,=[float(z['damage']) for z in ref if z['hotspot']==r['hotspot'] and float(z['beta'])==r['preload']]
        err=max(err,abs(val/d-1))
    wb.close()
    assert err<=1e-10
    print('MY points, preload points, relative mass and damage errors',len(m),len(pts),mass_err,err,flush=True)

def external():
    reg=records(root/'external_preprocessing/provenance/frozen_ehb_conditions_units_qc.csv')
    assert len(reg)==len({r['sample_id'] for r in reg})==28
    ex=data/'external'
    fits={}
    models={r['sample_id']:r['knots'] for r in load(ex/'ehb_monotone_models.json')['curves']}
    metrics={r['sample_id']:r for r in records(data/'publication_tables/external_fit_metrics_24.csv')}
    worst=0.
    nrow=bad=0
    for item in reg:
        s=item['sample_id']
        src=ex/'ehb'/(s+'.csv')
        assert sha(src)==item['source_sha256']
        with src.open(encoding='utf-8-sig',newline='') as h:
            reader=csv.reader(h)
            first=[next(reader) for _ in range(4)]
            assert [a.lower().replace(' ','') for a in first[3][:5]]==['lvdt1','lvdt2','pot1','pot2','load']
            original=[r[:5]for r in reader]
        stripped=records(ex/'ehb_extracted'/src.name)
        assert len(original)==len(stripped)==int(item['numeric_records'])
        nrow+=len(original)
        missing=0
        for row,(z,p) in enumerate(zip(original,stripped),5):
            assert int(p['source_row'])==row and len(z)==5
            for k,(a,b) in enumerate(zip(z,list(p.values())[1:6])):
                if a.strip()=='Invalid':
                    assert k==1 and s=='u18.8-2' and b=='Invalid'
                    missing+=1
                else:
                    assert float(a)==float(b) and math.isfinite(float(a))
            assert p['record_status']==('source_missing_or_invalid_preserved' if s=='u18.8-2' else 'all_five_numeric')
        assert int(item['missing_or_invalid_cells'])==missing
        bad+=missing
        xy=np.asarray([[float(u[2]),float(u[4])]for u in original],float)
        peak=np.argmax(xy[:,1])
        assert peak+5==int(item['first_global_load_peak_source_row'])
        if s not in models:
            assert item['parameter_group'] in {'demb66','demb106'}
            continue
        domain=sorted((x,y)for x,y in xy[:peak+1] if x>=0)
        grid,values,counts=[],[],[]
        for x,block in itertools.groupby(domain,key=lambda p:p[0]):
            v=[z[1]for z in block]
            grid.append(x)
            values.append(math.fsum(v)/len(v))
            counts.append(len(v))
        assert grid[0]==0 and int(metrics[s]['retained_prefix_rows'])==len(domain)
        adj=isotonic_regression(values,weights=counts).x
        for n in [33,65]:
            xs=np.linspace(0,grid[-1],n)
            ys=np.interp(xs,grid,adj)
            q=models[s][str(n)]
            close(xs,q['x_mm'])
            err=max(abs(ys-q['P_kN']))/xy[peak,1]
            worst=max(worst,err)
            assert err<=1e-10
            fits[s,n]=xs,ys
            if n==33:
                yhat=np.interp(np.array(domain)[:,0],xs,ys)
                res=yhat-np.array(domain)[:,1]
                close([np.mean(res**2)**0.5,100*np.mean(res**2)**0.5/xy[peak,1],max(abs(res))],[metrics[s][k]for k in ('RMSE_kN','RMSE_pct_peak','max_abs_residual_kN')],1e-10)
    assert bad==10950 and len(fits)==48
    print('external CSVs, rows, invalid LVDT2 cells, relative knot error',len(reg),nrow,bad,worst)
    calls=0
    diff=0.
    for r in records(root/'results/external_transfer/sensitivity.csv'):
        a,b=r['sample_A'],r['sample_B']
        for knots,n in [(33,129),(65,129),(33,257)]:
            m=min(fits[a,knots][0][-1],fits[b,knots][0][-1])
            close(m,r['common_max_mm'])
            x=np.linspace(0,m,n)
            i,j=np.triu_indices(n,1)
            def calc(key):
                f=np.interp(x,*fits[key,knots])
                w=(f[j]-f[i])/100
                return math.fsum(np.minimum(w**3,w**5))/len(i)
            u,v=calc(a),calc(b)
            diff=max(diff,abs(u-v-float(r[f'difference_{knots}_{n}']))/(u+v))
            calls+=1
    assert calls==36 and diff<=1e-10
    print('response contrasts and maximum normalized error',calls,diff)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions.')
    external()
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else root/'height_sensitivity/inputs'
    maps(sources(),folder)
