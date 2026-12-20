import numpy as np
import csv, json, math, sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
data=root/'data'
folder=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root/'results/margin_screen'
with (folder/'margin_screen.csv').open(encoding='utf-8-sig',newline='') as f:
    X=list(csv.DictReader(f))
with (root/'results/order_probability/order_probability.csv').open(encoding='utf-8-sig',newline='') as f:
    A={(int(z['pair_id']),float(z['epsilon']),z['law']):z for z in csv.DictReader(f) if z['builder']=='record'}
u,v,w=np.fromfile(data/'original_cycles.bin',dtype='<f8').reshape(-1,3).T
C=json.loads((data/'source_metadata.json').read_text(encoding='utf-8-sig'))
slopes={}
for idx in C['pre']:
    s=C['curves'][idx-1]
    x=s['x']
    y=np.array(s['y'])*s['stressFactor']
    r=np.abs(np.interp(v,x,y)-np.interp(u,x,y))
    z=r/(90*np.cbrt(.2))
    for eps in (.0005,.001):
        r1=z[z>0]
        switches=1/r1
        points=np.unique(np.r_[1-eps,switches[(1-eps<switches)&(switches<1+eps)],1+eps])
        val=[]
        for j,t in enumerate(points):
            f=r*t
            p5=w*5e-7*z*(z*t)**4
            p3=w*3*r/90*(f/90)**2/2e6
            if j>0:
                val.append(math.fsum(np.where(z*t>1+1e-12,p3,p5)))
            if j<len(points)-1:
                val.append(math.fsum(np.where(z*t>=1-1e-12,p3,p5)))
        slopes[s['hotspot'],s['preload'],eps]=[min(val)*(1-1e-10),max(val)*(1+1e-10),len(points)-2]
errors=[]
assert len(slopes)==24 and len(X)==60 and len(A)==120
for a in X:
    e=float(a['epsilon'])
    for lbl in ['high','low']:
        lo,hi,n=slopes[a['hotspot'],float(a['beta_'+lbl]),e]
        errors.extend([abs(lo/float(a[lbl+'_min'])-1),abs(hi/float(a[lbl+'_max'])-1)])
        assert n==int(a['switches_'+lbl])
    for law,measure,k in [('uniform','product','uniform_product'),('uniform','supremum','uniform_supremum'),('triangular','supremum','triangular_supremum'),('triangular','product','triangular_product')]:
        b=A[int(a['pair_id']),e,law]
        assert float(a[k+'_floor'])<=float(b[measure+'_upper'])+1e-12
        assert float(a[k+'_cap'])>=float(b[measure+'_lower'])-1e-12
assert len(errors)==240 and max(errors)<1e-10
print('Derivative comparisons',len(errors),'maximum relative error',max(errors))
for key in ['uniform_product','uniform_supremum','triangular_supremum','triangular_product']:
    gap=[100*(float(a[key+'_cap'])-float(a[key+'_floor'])) for a in X]
    print(key,'largest width in percentage points',max(gap))
print('Largest slope deviation',max(float(a['slope_deviation']) for a in X))
def tri_cdf(x):
    return 0. if x<=0 else 2*x*x if x<=.5 else 1-2*(1-x)**2 if x<1 else 1.

def area(r):
    vals=sorted({0.,.5,1.,*(t for t in [r,r-.5,r-1] if 0.<t<1.)})
    q=math.sqrt(.6)
    total=0.
    for x,y in zip(vals,vals[1:]):
        for a,b in [(-q,5/9),(q,5/9),(0.,8/9)]:
            u=(y+x)*.5+a*(y-x)*.5
            total+=b*(y-x)*.5*4*min(u,1-u)*tri_cdf(r-u)
    return total

def c4(r):
    return sum((-1)**j*math.comb(4,j)*max(0.,2*r-j)**4 for j in range(5))/24

err=[]
for a in X:
    e=float(a['epsilon'])
    d=float(a['slope_deviation'])
    assert 0<=d<1
    rlo=max(0.,1-float(a['critical_upper'])/e)*(1-.5*d)
    rhi=max(0.,1-float(a['critical_lower'])/e)*(1+.5*d/(1-d))
    for tag,r in [('floor',rlo),('cap',rhi)]:
        v0=float(a['triangular_product_'+tag])
        err.append(max(abs(v0-area(r)),abs(c4(r)-area(r))))
assert len(err)==120 and max(err)<1e-12
control=max(abs(c4(x)-area(x)) for x in np.linspace(0,2,257))
assert control<1e-12
print('Triangular product bounds',len(err),'max absolute difference',max(err),'check grid',control)
