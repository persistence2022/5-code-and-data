from pathlib import Path
import itertools
import sys
from scipy.io import loadmat
import numpy as np
import math
from check_coupling_limits import records,key
from check_order_probabilities import maps,phi,cf

root=Path(__file__).resolve().parents[1]
out=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root/'results/fixed_placement'
ref=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else root/'results/preload_analysis'
ang=Path(sys.argv[3]).resolve() if len(sys.argv)>3 else root/'results/order_probability'
lim=Path(sys.argv[4]).resolve() if len(sys.argv)>4 else root/'results/coupling_limits'
def curves(hot,beta,u,v,w,g):
    x,y=maps[hot,beta]
    r=np.interp(v,x,y)-np.interp(u,x,y)
    below=g[-1]*r<1
    above=g[0]*r>1
    y=math.fsum(w[above]*r[above]**3)*g**3+math.fsum(w[below]*r[below]**5)*g**5
    val=1e-7*y
    for z,a in zip(r[~(below|above)],w[~(below|above)]):
        val+=a*phi(g*z)
    for k in (0,len(g)//2,len(g)-1):
        assert abs(val[k]/math.fsum(w*phi(g[k]*r))-1)<1e-10
    return val
def verify():
    d=records(out/'placement.csv')
    raw=np.fromfile(out/'placement.bin',dtype='<f8').reshape(-1,3)
    assert len(d)==len(raw)==8704
    assert np.allclose([[float(x[k]) for k in ('lower_kNm','upper_kNm','mass')]for x in d],raw,rtol=1e-14,atol=0)
    q={(key(a),a['law']):a for a in records(out/'fixed_order.csv')}
    h={(key(a),a['law']):a for a in records(ang/'order_probability.csv')}
    j={(key(a),a['law']):a for a in records(lim/'coupling_infimum.csv')}
    assert len(h)==len(j)==152 and len(q)==32
    idx=0
    x=np.linspace(0,1,131073)
    misses=[]
    drift=[]
    gaps=[]
    for (pair,m,n),vals in itertools.groupby(d,lambda v:(int(v['pair_id']),v['builder'],int(v['cells']))):
        s=list(vals)
        assert len(s)==n and list(range(1,n+1))==[int(v['label']) for v in s]
        b=loadmat(ref/f'archive_{m}_{n}.mat')['G']
        u,v,w=raw[idx:idx+n].T
        idx+=n
        assert np.all((b[:,0]<=u)&(u<=b[:,1])&(b[:,2]<=v)&(v<=b[:,3])&(u<=v)) and np.array_equal(b[:,4],w)
        for e in [.0005,.001]:
            r=s[0]
            g=1-e+2*e*x
            a,b=(curves(r['hotspot'],float(r[key0]),u,v,w,g) for key0 in ['beta_high','beta_low'])
            y=np.interp(a,b,x)
            for p in ('uniform','triangular'):
                label=((pair,e,m,n),p)
                r=q.pop(label)
                refval=float(r['unit_contrast'])
                drift.append(abs(a[65536]-b[65536]-refval)/(a[65536]+b[65536]))
                assert drift[-1]<1e-10
                xx=cf(x,p)
                yy=cf(y,p)
                for name,est in [('product',np.sum(np.diff(xx)*(1-(yy[1:]+yy[:-1])/2))),('supremum',1-np.max(yy-xx)),('infimum',np.max(xx-yy))]:
                    low=float(r[name+'_lower'])
                    high=float(r[name+'_upper'])
                    upper=float((j if name=='infimum' else h)[label][name+'_upper'])
                    misses.append(max(low-est,est-high,0))
                    gaps.append(abs(max(0,upper-low)-float(r[name+'_gap_cap'])))
                    assert low<=upper+1e-12 and 0<=high-low<=2e-5 and gaps[-1]<=1e-12 and misses[-1]<=1e-12
    assert not q and idx==8704 and len(misses)==96
    print('Witness rows, probability checks, normalized discrepancy, bracket miss, gap discrepancy',idx,len(misses),max(drift),max(misses),max(gaps))
if __name__=='__main__':
    verify()
