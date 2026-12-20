from pathlib import Path
import argparse, csv, json
import numpy as np

here=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description='Full-record ranking under simultaneous scale and ordinate errors')
parser.add_argument('--data',type=Path,default=here.parents[1]/'data')
parser.add_argument('--out',type=Path,default=here/'results')
args=parser.parse_args()
data=json.loads((args.data/'source_metadata.json').read_text('utf-8-sig'))
curves=[data['curves'][i-1] for i in data['pre']]
c=curves[0]['stressFactor']
x=np.asarray(curves[0]['x'])
Y=-np.array([z['y'] for z in curves])
u,v,w=np.fromfile(args.data/'original_cycles.bin','<f8').reshape(-1,3).T.copy()
assert all(z['stressFactor']==c and np.array_equal(x,z['x']) for z in curves)
assert len(u)==181009 and np.all(u<=v) and x[0]<=u.min()<=v.max()<=x[-1]
assert np.min(np.diff(Y,axis=1))>0 and np.min(w)>=0
limit=min(2.,.49*np.min(np.diff(Y,axis=1)))
knee=90*.2**(1/3)
def basis(z):
    j=np.searchsorted(x,z,side='right').clip(1,len(x)-1)
    t=(z-x[j-1])/(x[j]-x[j-1])
    return [(j-1,1-t),(j,t)]
terms=basis(v)+[(i,-f) for i,f in basis(u)]
norm=np.empty(len(u))
eye=np.eye(len(x))
for start in range(0,len(u),4096):
    s=slice(start,start+4096)
    norm[s]=abs(sum(f[s,None]*eye[j[s]] for j,f in terms)).sum(1)
def ranges(y):
    return (np.interp(v,x,y)-np.interp(u,x,y))*c/knee
def damage(r):
    z=r.clip(min=0)
    zz=z*z
    return np.sum(w*z*zz*np.minimum(zz,1.))*1e-7
def direction(r):
    deriv=w*np.where(r<1,5*r**4,3*r**2)
    return np.sign(sum(np.bincount(j,weights=f*deriv,minlength=len(x)) for j,f in terms))
R=[ranges(y) for y in Y]
D=[damage(r) for r in R]
S=[direction(r) for r in R]
V=[ranges(s) for s in S]
E=norm*c/knee
def solve(f):
    a,b=0.,limit
    assert f(a)>0 and f(b)<0
    for _ in range(30):
        q=(a+b)/2
        if f(q)>0:a=q
        else:b=q
    return a,b
def calculate(h,l,eps):
    low,high=1-eps,1+eps
    def lower(q):
        return damage(low*(R[h]-q*E))-damage(high*(R[l]+q*E))
    def path(q):
        return damage(low*(R[h]-q*V[h]))-damage(high*(R[l]+q*V[l]))
    if lower(0)<=0:return 0.,0.,'scale',lower(0)/D[h]
    a=solve(lower)[0]
    b=solve(path)[1]+1e-9
    assert a<=b<=limit and lower(a)>0
    yh=Y[h]-b*S[h]
    yl=Y[l]+b*S[l]
    assert np.min(np.diff(yh))>0 and np.min(np.diff(yl))>0
    gap=damage(low*ranges(yh))-damage(high*ranges(yl))
    assert gap<=0
    return a,b,'joint' if eps else 'ordinates',gap/D[h]
args.out.mkdir(exist_ok=True,parents=True)
rows=[]
for pct in [0.,.025,.05,.075,.1]:
    pair=0
    for offset in (0,6):
        for a in range(offset+1,offset+6):
            for b in range(offset,a):
                pair+=1
                h,l=(a,b) if D[a]>D[b] else (b,a)
                row=calculate(h,l,pct/100)
                rows.append([pair,curves[a]['hotspot'],curves[a]['preload'],curves[b]['preload'],pct,*row])
    assert pair==30
with (args.out/'joint_radii.csv').open('w',newline='',encoding='utf8') as fp:
    writer=csv.writer(fp)
    writer.writerow('pair_S12 weld beta_A beta_B amplitude_pct safe_MPa witness_MPa perturbation opposing_gap_over_higher'.split())
    writer.writerows(rows)
