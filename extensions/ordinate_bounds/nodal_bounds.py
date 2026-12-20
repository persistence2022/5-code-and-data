from pathlib import Path
from itertools import combinations
import csv, json, argparse
import numpy as np
base=Path(__file__).resolve().parents[2]
a=argparse.ArgumentParser(description='Bounds on full-record ordering stability under independent nodal error boxes.\nRun with Python and NumPy. The supplied results use the complete 11.5 m record.\nNo stochastic independence or distribution is assumed. The radius is in MPa\nbefore the common stress correction. This check is separate from scale uncertainty.\n')
a.add_argument('--data',type=Path,default=base/'data')
a.add_argument('--out',type=Path,default=Path(__file__).resolve().parent/'results')
args=a.parse_args()
args.out.mkdir(exist_ok=True,parents=True)
meta=json.loads((args.data/'source_metadata.json').read_text('utf-8-sig'))
curves=[meta['curves'][j-1] for j in meta['pre']]
u,v,w=np.fromfile(args.data/'original_cycles.bin','<f8').reshape(-1,3).T
assert len(u)==181009 and np.all(u<=v) and np.all(w>=0)
x=np.array(curves[0]['x'])
Y=-np.array([q['y'] for q in curves])
c=curves[0]['stressFactor']
assert all(np.array_equal(q['x'],x) and c==q['stressFactor'] for q in curves)
assert np.all(np.diff(Y,axis=1)>0) and x[0]<=u.min()<=v.max()<=x[-1]

limit=min(2.,.49*np.min(np.diff(Y,axis=1)))
def phi(z):

    j=np.clip(np.searchsorted(x,z,side='right')-1,0,len(x)-2)
    t=(z-x[j])/(x[j+1]-x[j])
    return j,1-t,t
j,a0,a1=phi(u)
k,b0,b1=phi(v)
terms=[(j,-a0),(j+1,-a1),(k,b0),(k+1,b1)]

l1=np.where(k==j,2*np.abs(b1-a1),np.where(k==j+1,a0+abs(b0-a1)+b1,2.))
assert np.min(l1)>=0 and np.max(l1)<=2+1e-14
def ranges(y):
    return c*sum(f*y[h] for h,f in terms)

for start in range(0,len(w),4096):
    chunk=slice(start,start+4096)
    I=np.eye(len(x))
    H=sum(f[chunk,None]*I[h[chunk]] for h,f in terms)
    assert np.allclose(np.sum(abs(H),axis=1),l1[chunk],atol=2e-15,rtol=0)
K=90*.2**(1/3)
def D(r):
    z=np.maximum(0,r)/K
    return np.sum(w*np.minimum(z**3,z**5))*1e-7
def slope(r):
    z=r/K
    cost=w*np.where(z<1,5*z**4,3*z**2)*1e-7*c/K
    return sum(np.bincount(h,weights=cost*f,minlength=len(x)) for h,f in terms)
R=[ranges(y) for y in Y]
V=[D(r) for r in R]
dirn=[np.sign(slope(r)) for r in R]
shift=[ranges(s) for s in dirn]
for q,r,s in zip(curves,R,shift):
    ref=c*(np.interp(u,x,q['y'])-np.interp(v,x,q['y']))
    assert np.max(abs(r-ref))<1e-12 and abs(D(r)-D(ref))<1e-13*D(ref)
    assert np.all(abs(s)<=c*l1+1e-13)
def bracket(f):
    lo,hi=0.,limit
    assert f(0)>0
    if f(hi)>0:return hi,None
    for _ in range(32):
        mid=(lo+hi)*.5
        if f(mid)>0:lo=mid
        else:hi=mid
    return lo,hi
rows=[];wit=[]
for offset in (0,6):
    for a in range(offset+1,offset+6):
        for b in range(offset,a):
            h,l=(a,b) if V[a]>V[b] else (b,a)
            def lower(t):return D(R[h]-c*l1*t)-D(R[l]+c*l1*t)
            def witness(t):return D(R[h]-shift[h]*t)-D(R[l]+shift[l]*t)
            lo,_=bracket(lower)
            _,hi=bracket(witness)
            assert lower(lo)>0 and (hi is None or (hi>=lo and witness(hi)<=0))
            if hi is not None:

                obtained=[]
                for m,sg in [(h,-1),(l,1)]:
                    raw=-(Y[m]+sg*hi*dirn[m])
                    assert np.all(np.diff(raw)<0)
                    obtained.append(D(c*(np.interp(u,x,raw)-np.interp(v,x,raw))))
                    for u0,z in zip(x,raw):
                        wit.append([len(rows)+1,curves[m]['name'],u0,z])
                assert obtained[0] <= obtained[1] + 1e-13*V[h]
            rows.append([len(rows)+1,curves[a]['hotspot'],curves[a]['preload'],curves[b]['preload'],
                         100*(V[a]/V[b]-1),lo,hi,lower(lo)/V[h],witness(hi)/V[h] if hi else None])
for name,header,lines in [('radii','pair_S12 weld beta_A beta_B baseline_change_pct safe_MPa witness_MPa safe_residual_normalized witness_residual_normalized',rows),
                         ('witnesses','pair_S12 curve My_kNm signed_stress_MPa',wit)]:
    with (args.out/(name+'.csv')).open('w',encoding='utf-8',newline='') as fh:
        wr=csv.writer(fh);wr.writerow(header.split());wr.writerows(lines)
print('safe monotonicity range tested (MPa)',limit)
for row in rows: print(row[0],*[round(float(q),9) if q is not None else None for q in row[4:7]])

