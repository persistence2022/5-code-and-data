from pathlib import Path
import csv,itertools,json,math,sys
import openpyxl
import numpy as np

base=Path(__file__).resolve().parents[1]
folder=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else base/'results/weight_assignment'
src=base/'data/source_originals'
def rd(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def keyed(lines):
    r={str(a).strip().lower():float(b) for a,b in lines if a}
    assert len(r)==342
    return r
def index(p):
    return keyed([s.split() for s in p.read_text('utf-8-sig').splitlines() if s.strip() and not s.startswith('工况')])
def triples():
    files=next(src.rglob('发生次数.xlsx'))
    raw=index(files.with_suffix('.txt'))
    averaged=index(files.parent/'TOTAL/NumberTotal.txt')
    doc=openpyxl.load_workbook(files,data_only=True,read_only=True)
    sheet=keyed(doc['发生次数原始'].iter_rows(max_col=2,values_only=True))
    doc.close()
    records=rd(base/'data/derived_provenance/case_weight_alignment.csv')
    assert len(records)==len({v['data_hash'] for v in records})==342
    groups={}
    weights=[]
    for i,row in enumerate(records):
        a,b=[Path(row[k]).stem.lower() for k in ('original','renamed')]
        if b not in sheet:
            assert b==a+'s1' and row['DLC'] in ('dlc3.1','dlc4.1')
        x=[averaged[b],raw[a],sheet[b if b in sheet else a]]
        check=[float(row[k]) for k in ('weight_total','weight_original','weight_xlsx_original')]
        assert np.allclose(x,check,atol=0,rtol=5e-15),(a,b,x,check)
        weights.append(x)
        block=tuple(row[k] for k in ('DLC','yaw_deg','wind_speed_mps','record_duration_s'))
        groups.setdefault(block,[]).append(i)
    y=np.array(weights)
    assert np.count_nonzero(y[:,1]!=y[:,2])==93
    assert sorted(map(len,groups.values()))==[1]*6+[6]*56
    wt=y/np.array([math.fsum(a) for a in y.T])
    choice=[];big=0.
    for case in groups.values():
        assert np.ptp(y[case,0])==0 and np.array_equal(np.sort(y[case,1]),np.sort(y[case,2]))
        z=wt[case,1]*math.fsum(wt[case,0])/math.fsum(wt[case,1])
        big=max(big,np.max(abs(z/wt[case,1]-1)))
        choice.append((case,np.array(list(itertools.permutations(z)))))
    assert big<1e-7
    print('histories, blocks, permutations per corner, maximum relative block rescaling',len(records),len(choice),sum(len(w) for _,w in choice),big)
    return wt,choice
wt,choice=triples()
cy=np.fromfile(base/'height_sensitivity/inputs/cycles115.bin',dtype='<f8').reshape(-1,4)
caseid=cy[:,3].astype('int64')-1
assert np.array_equal(caseid+1,cy[:,3]) and set(cy[:,2])=={.5,1.}
data=json.loads((base/'data/source_metadata.json').read_text('utf-8-sig'))
a0={}
for k in data['pre']:
    c=data['curves'][k-1]
    x=c['x'];y=np.asarray(c['y'])
    r=abs(np.interp(cy[:,0],x,y)-np.interp(cy[:,1],x,y))
    a0[c['hotspot'],float(c['preload'])]=r*c['stressFactor']
def dmg(h,s):
    r=a0[h]*s
    knee=90/np.cbrt(5.)
    d=np.where(r<knee,(r/knee)**5/1e7,(r/90)**3/2e6)
    return np.bincount(caseid,weights=d*cy[:,2],minlength=342)
def corner(a,b,k,s):
    z=dmg(a,1+s)-k*dmg(b,1-s)
    vals=[weights@z[ix] for ix,weights in choice]
    return math.fsum(min(v)for v in vals),math.fsum(max(v)for v in vals),wt.T@z
def labs(row):
    return [(row['hotspot'],float(row[k]))for k in ('beta_A','beta_B')]
def sign(l,h,s):
    return int(l>1e-10*s)-int(h< -1e-10*s)
if __name__=='__main__':
    rows=rd(folder/'weight_bounds.csv')
    margins=rd(folder/'weight_margins.csv')
    reference=rd(base/'extensions/scale_robustness/results/scale_sensitivity/scale_margins.csv')
    assert len(rows)==270 and len(margins)==len(reference)==30
    err=0.;gap=0.;n=0;seen=set()
    for row in rows:
        p=int(row['pair_id']);a,b=labs(row);e=float(row['epsilon']);tau=float(row['threshold_pct'])/100
        seen.add((p,e,tau))
        ref=reference[p-1];assert labs(ref)==[a,b]
        scale=float(ref['D_A'])+float(ref['D_B'])
        l,_,lo=corner(a,b,1+tau,-e);_,h,hi=corner(a,b,1+tau,e);n+=2
        err=max(err,abs(l-float(row['lower']))/scale,abs(h-float(row['upper']))/scale)
        assert int(row['sign_permutation'])==sign(l,h,scale)
        if not tau and not e:
            gap=max(gap,abs(float(ref['relative_change_pct'])-float(row['primary_change_pct'])))
        for i,lab in enumerate(('primary','text','sheet')):
            assert int(row['sign_'+lab])==sign(lo[i],hi[i],scale)
            err=max(err,abs(lo[i]-float(row[lab+'_lower']))/scale,abs(hi[i]-float(row[lab+'_upper']))/scale)
        if not e and not tau:
            cand=dmg(a,1);den=dmg(b,1)
            for i,lab in enumerate(('primary','text','sheet')):
                gap=max(gap,abs(100*((wt[:,i]@cand)/(wt[:,i]@den)-1)-float(row[lab+'_change_pct'])))
    assert len(seen)==270
    for z,ref in zip(margins,reference):
        a,b=labs(z);s=int(z['sign']);assert s==int(ref['sign'])
        assert labs(ref)==[a,b]
        scale=float(ref['D_A'])+float(ref['D_B'])
        ab=[float(z['amplitude_'+k]) for k in ('lo','hi')]
        assert 0<=ab[1]-ab[0]<=1e-11
        zz=[]
        for k,e in zip(('lo','hi'),ab):
            l,h,_=corner(a,b,1,-s*e);n+=1
            val=l if s>0 else -h
            zz.append(val/scale)
            err=max(err,abs(val-float(z['oriented_at_'+k]))/scale)
        if z['status']=='crossing':
            assert zz[0]>=-1e-10 and zz[1]<=1e-10 and ab[1]<=float(ref['epsilon_upper'])+1e-10
        elif z['status']=='lost_at_zero':
            assert ab[1]==0 and zz[1]<=1e-10
        else:
            assert z['status']=='above_grid' and ab[0]==.001 and zz[0]>=-1e-10
    print('corner checks, normalized discrepancy, percentage-point discrepancy',n,err,gap)
    assert err<=1e-10 and gap<=1e-10
