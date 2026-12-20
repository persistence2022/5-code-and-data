from pathlib import Path
import sys
import csv
import math
import json
from itertools import groupby, permutations
import numpy as np

base = Path(__file__).resolve().parents[1]
folder = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else base/'results'/'order_probability'
ref = base/'results'/'preload_analysis'
data = base/'data'
u,v,w = np.fromfile(data/'original_cycles.bin',dtype='<f8').reshape(-1,3).T
r0 = 90/np.cbrt(5.)
d = json.loads((data/'source_metadata.json').read_text(encoding='utf-8-sig'))
maps = {}
for idx in d['pre']:
    source = d['curves'][idx-1]
    x = np.array(source['x'])
    y = -np.array(source['y'])*source['stressFactor']/r0
    assert np.all(np.diff(y)>=0) and x[0]<=u.min()<=v.max()<=x[-1]
    maps[source['hotspot'],float(source['preload'])] = (x,y)

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as h:
        return list(csv.DictReader(h))

def cf(z,law):
    if law=='uniform':
        return z
    assert law=='triangular'
    return np.where(z<=.5,2*z*z,1-2*(1-z)**2)

def phi(z):
    return np.minimum(z**3,z**5)*1e-7

def damage(hot,beta,t):
    x,y = maps[hot,beta]
    r = np.interp(v,x,y)-np.interp(u,x,y)
    i = r*t[-1]<=1
    j = r*t[0]>=1
    f = math.fsum(w[i]*r[i]**5)*1e-7*t**5+math.fsum(w[j]*r[j]**3)*1e-7*t**3
    for a,b in zip(r[~(i|j)],w[~(i|j)]):
        f += b*phi(a*t)
    for k in (0,len(t)//2,len(t)-1):
        assert abs(f[k]-math.fsum(w*phi(r*t[k])))<1e-10*f[k]
    return f

def test_rows():
    n = 131072
    x = np.arange(n+1)/n
    seen = set()
    errors = []
    for e in (.0005,.001):
        t = 1-e+2*e*x
        curves = {h:damage(*h,t)for h in maps}
        for a in bounds:
            if a['builder']!='record' or e!=float(a['epsilon']):
                continue
            law = a['law']
            key = label(a)
            assert key not in seen
            seen.add(key)
            dh,dl = (curves[a['hotspot'],float(a[z])] for z in ('beta_high','beta_low'))
            assert np.all(dh>dl)
            y = np.interp(dh,dl,x)
            fx = cf(x,law)
            fy = cf(y,law)
            pd = np.sum(np.diff(fx)*(1-.5*(fy[:-1]+fy[1:])))
            ps = 1+np.min(fx-fy)
            for j,val in zip(['product','supremum'],[pd,ps]):
                e1,e2 = (float(a[j+'_'+q]) for q in ('lower','upper'))
                errors.append(max(e1-val,val-e2,0))
                assert errors[-1]<5e-13,(key,j,e1,e2,val)
            assert ps+1e-13>=pd
    assert len(seen)==120
    return max(errors)

def edges(g,hi,lo):
    xx = np.union1d(hi[0],lo[0])
    box = []
    for i,(a,b,c,d0,*_) in enumerate(g):
        us = np.r_[a,xx[(a<xx)&(xx<b)],b]
        vs = np.r_[c,xx[(c<xx)&(xx<d0)],d0]
        for l in us:
            for v0,v1 in zip(vs,vs[1:]):
                if v1>=l:
                    box.append((i,l,max(l,v0),l,v1))
        for k in vs:
            for u0,u1 in zip(us,us[1:]):
                if u0<=k:
                    box.append((i,min(k,u1),k,u0,k))
    ids,a,b,c,d0 = np.array(box).T
    def diff(z):
        s = np.interp(np.array([a,b,c,d0]),*z)
        return s[1]-s[0],s[3]-s[2]
    A,B = diff(hi)
    C,D = diff(lo)
    return ids.astype(int),A,B,C,D

def edge_min(e,sh,sl,weights):
    ix,a,b,c,f = e
    a,b,c,f = sh*a,sh*b,sl*c,sl*f
    m = np.minimum(phi(a)-phi(c),phi(b)-phi(f))
    j = np.where((b>a)&(f>c))[0]
    p,q = a[j],c[j]
    r,s = b[j]-p,f[j]-q
    z = m[j]
    def val(t):
        t = np.clip(t,0,1)
        return phi(p+r*t)-phi(q+s*t)
    with np.errstate(divide='ignore',invalid='ignore'):
        for t in ((1-p)/r,(1-q)/s):
            z = np.fmin(z,val(t))
        for exponent in (2,4):
            ratio = (s/r)**(1/exponent)
            z = np.fmin(z,val((q*ratio-p)/(r-s*ratio)))
        for u1,v1,du,dv in [(p,q,r,s),(q,p,s,r)]:
            slope = dv/du
            scale = np.sqrt(.6*slope)
            linear = slope*scale
            const = (v1-slope*u1)*scale
            discr = linear**2+4*const
            root = .5*(linear+np.sqrt(np.maximum(0,discr)))
            for x1 in (root,-const/root):
                z = np.fmin(z,val((x1-u1)/du))
    m[j] = z
    vals = np.full(len(weights),np.inf)
    np.minimum.at(vals,ix,m)
    assert np.isfinite(vals).all()
    return weights@vals

def label(x):
    return (int(x['pair_id']),float(x['epsilon']),x['builder'],int(x['cells']),x['law'])

def check_paths():
    from scipy.io import loadmat
    front = read(folder/'order_frontiers.csv')
    by = {label(z):z for z in bounds}
    corner = read(folder/'frontier_extrema.csv')
    joint = read(base/'results/joint_uncertainty/joint_information_scale.csv')
    errors = []
    evaluations = 0
    found = set()
    for group,rows in groupby(front,lambda r:(r['hotspot'],float(r['epsilon']),r['builder'],int(r['cells']))):
        hot,e,builder,nc = group
        rows = list(rows)
        n = len(rows)-1
        z = rows[0]
        assert group not in found
        found.add(group)
        bh,bl = (float(z[k])for k in ('beta_high','beta_low'))
        G = loadmat(ref/f'archive_{builder}_{nc}.mat')['G']
        w1 = G[:,4]
        E = edges(G,maps[hot,bh],maps[hot,bl])
        t = np.linspace(1-e,1+e,n+1)
        dh,dl = damage(hot,bh,t),damage(hot,bl,t)
        sc = dh[n//2]+dl[n//2]
        r = next(p for p in corner if (p['hotspot'],float(p['epsilon']),p['builder'],int(p['cells']))==group)
        tol = float(r['normalized_guard'])*sc
        p = next(p for p in joint if (p['hotspot'],float(p['epsilon']),p['builder'],int(p['cells']))==group)
        old = float(p['lower_pct_DB']) if bh==.5 else -float(p['upper_pct_DB'])
        refd = dh[n//2] if bh==1 else dl[n//2]
        assert abs(old*.01*refd-float(r['min_corner']))<=tol+sc*1e-13
        cache = {}
        def fun(i,j):
            if (i,j) not in cache:
                v1 = edge_min(E,t[i],t[j],w1)
                cache[i,j] = v1
                assert v1<=dh[i]-dl[j]+tol
            return cache[i,j]
        for i,j,k in [(0,n,'min_corner'),(n,0,'max_corner'),(n//2,n//2,'center')]:
            errors.append(abs(fun(i,j)-float(r[k]))/sc)
            assert errors[-1]<=1e-10,(group,i,j,k,errors[-1])
        inner = np.array([int(z['inner_cut']) for z in rows])
        outer = np.array([int(z['outer_cut']) for z in rows])
        for v0,lim in [(inner,-tol),(outer,tol)]:
            assert len(v0)==n+1 and np.all(np.diff(v0)>=0)
            for i,j in enumerate(v0):
                if j<=n and (i==n or v0[i+1]!=j):
                    assert fun(i,j)<=lim+sc*1e-12,(group,i,j,'inside')
                if j>0 and (i==0 or v0[i-1]!=j):
                    assert fun(i,j-1)>=lim-sc*1e-12,(group,i,j,'outside')
        for law in ('uniform','triangular'):
            tkey = int(z['pair_id']),e,builder,nc,law
            a = by[tkey]
            b = by[tkey[0],e,'record',0,law]
            fx = cf(np.arange(n+1)/n,law)
            for cut,side in [(np.minimum(n,inner[1:]),'lower'),(np.maximum(0,outer[:-1]-1),'upper')]:
                sup = np.min(fx[:-1]+(1-fx[cut]))
                prod = (1-fx[cut])@np.diff(fx)
                for j,val in zip(['supremum','product'],[sup,prod]):
                    assert abs(val-float(a[j+'_'+side]))<5e-13
                    assert float(b[j+'_lower'])<=float(a[j+'_upper'])+1e-13
            assert all(float(a[k+'_upper'])-float(a[k+'_lower'])<=.004 for k in ['product','supremum'])
        evaluations+=len(cache)
        print(group,len(cache),max(errors),flush=True)
    assert len(found)==16
    return evaluations,max(errors)

def assignment():
    from scipy.optimize import linear_sum_assignment
    worst = 0
    for n in (2,3,5,7,9,16,27):
        for f in (np.arange(n),np.minimum(n,np.arange(n)*2),np.sort((np.arange(n)*7+2)%(n+1)),np.full(n,n),np.zeros(n),np.arange(n)+1):
            z = np.arange(n)[None,:]>=f[:,None]
            i,j = linear_sum_assignment(z.astype(float),maximize=True)
            x = (n-max(0,int(np.max(f-np.arange(n)))))/n
            worst = max(worst,abs(np.mean(z[i,j])-x))
    assert worst<1e-14
    return worst

if __name__ == '__main__':
    bounds = read(folder/'order_probability.csv')
    assert len(bounds)==len(set(map(label,bounds)))==152
    print('Assignment',assignment(),flush=True)
    print('Full records',test_rows(),flush=True)
    print('Compressed records',check_paths(),flush=True)