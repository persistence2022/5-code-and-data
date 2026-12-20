from pathlib import Path
import math
import itertools
import csv
import json
import sys
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad

root=Path(__file__).resolve().parents[1]
out=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root/'results/coupling_limits'
order=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else root/'results/order_probability'

def records(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def match(end,cap):
    cursor=0
    for j,c in enumerate(cap):
        cursor+=min(end[j+1]-end[j],max(0,c-cursor))
    return end[-1]-cursor

def brute():
    ncase=0
    for n in range(1,6):
        for c in itertools.combinations_with_replacement(range(n+1),n):
            exact=min(sum(j>=v for v,j in zip(c,p)) for p in itertools.permutations(range(n)))
            assert match(list(range(n+1)),c)==exact
            ncase+=1
    print('Discrete matching checks',ncase)

def key(z):
    return int(z['pair_id']),float(z['epsilon']),z['builder'],int(z['cells'])
def group_test():
    rule=records(out/'coupling_infimum.csv')
    events={(key(a),a['law']):a for a in records(order/'order_probability.csv')}
    assert len(rule)==len(events)==152
    frontier={}
    for r in records(order/'order_frontiers.csv'):
        f=frontier.setdefault(key(r),[])
        assert int(r['column'])==len(f)
        f.append([int(r['inner_cut']),int(r['outer_cut'])])
    assert len(frontier)==16
    common={(int(r['pair_id']),float(r['epsilon'])):r for r in records(root/'results/scale_dependence/scale_dependence.csv')}
    errors=[]
    for z in rule:
        idx=key(z)
        mode=z['law']
        r=events.pop((idx,mode))
        for col in ['hotspot','beta_A','beta_B','beta_high','beta_low','intervals']:
            assert z[col]==r[col]
        low=float(z['infimum_lower'])
        high=float(z['infimum_upper'])
        assert 0<=low<=high<=float(r['supremum_upper'])+1e-12 and low<=float(r['product_upper'])+1e-12
        if idx[2]=='record':
            p=common[idx[:2]]
            assert float(p['common_min_pct'])*float(p['common_max_pct'])>0 and low==high==0
            continue
        for k,tag in [(1,''),(2,'coarse_')]:
            f=frontier[idx][::k]
            n=len(f)-1
            assert n*k==1024
            if mode=='uniform':
                rank=list(range(n+1))
            else:
                assert mode=='triangular'
                rank=[2*j*j if 2*j<=n else n*n-2*(n-j)**2 for j in range(n+1)]
            accept=[rank[min(n,(v[0]+k-1)//k)] for v in f[1:]]
            maybe=[rank[max(0,(v[1]+k-1)//k-1)] for v in f[:-1]]
            for name,counts in [('lower',accept),('upper',maybe)]:
                optimum=match(rank,counts)/rank[-1]
                errors.append(abs(float(z[tag+'infimum_'+name])-optimum))
                assert errors[-1]<=1e-12
    assert len(errors)==128 and not events
    print('Staircase bounds, largest absolute discrepancy',len(errors),max(errors))

def check_coeff(a,b):
    def line(x):
        return max(0,b*(1-x/a))
    q1=quad(line,0,a,epsabs=1e-13,epsrel=1e-13)[0]
    q2=min(x+line(x) for x in (0,a))
    q3=quad(lambda x:8*x*line(x)**2,0,a,epsabs=1e-13,epsrel=1e-13)[0]
    res=minimize_scalar(lambda x:2*x**2+2*line(x)**2,bounds=(0,a),method='bounded',options={'xatol':1e-13})
    assert res.success
    return np.array([q1,q2,q3,res.fun])

def derivatives():
    records0=records(out/'onset_coefficients.csv')
    assert len(records0)==30
    m=json.loads((root/'data/source_metadata.json').read_text(encoding='utf-8-sig'))
    x,y,w=np.fromfile(root/'data/original_cycles.bin',dtype='<f8').reshape(-1,3).T
    z={}
    for i in m['pre']:
        c=m['curves'][i-1]
        sv=np.array(c['y'])*c['stressFactor']/90*np.cbrt(5)
        r=np.abs(np.interp(y,c['x'],sv)-np.interp(x,c['x'],sv))
        z[c['hotspot'],float(c['preload'])]=r
    def aggregate(t,v):
        r=t*v
        return np.sum(w*np.where(r>1,r**3,r**5))*1e-7
    def slope(t,v):
        r=t*v
        return math.fsum(w*v*np.where(r>1,3*r**2,5*r**4))*1e-7
    mu=records(root/'extensions/scale_robustness/results/scale_sensitivity/scale_margins.csv')
    dt=[]
    err=[]
    for j,t in enumerate(records0):
        assert int(t['pair_id'])==int(mu[j]['pair_id'])==j+1
        v,u=(z[t['hotspot'],float(t[k])] for k in ['beta_high','beta_low'])
        difference=lambda e:aggregate(1-e,v)-aggregate(1+e,u)
        assert difference(0)>0
        star=brentq(difference,0,.005,xtol=2e-16,rtol=1e-15)
        assert float(mu[j]['epsilon_lower'])-1e-13<=star<=float(mu[j]['epsilon_upper'])+1e-13
        dt.append(abs(star-float(t['first_tie'])))
        assert dt[-1]<1e-12
        if int(t['rows_crossing_knee']) or float(t['knee_clearance'])<=1e-12:
            assert math.isnan(float(t['derivative_high']))
            continue
        assert min(np.min(np.abs((1-star)*v-1)),np.min(np.abs((1+star)*u-1)))>1e-12
        A=slope(1-star,v)
        B=slope(1+star,u)
        a=.5*(1+B/A)
        b=.5*(1+A/B)
        values=np.r_[A,B,a,b,check_coeff(a,b)]
        cols=['derivative_high','derivative_low','intercept_x','intercept_v','leading_uniform_independent','leading_uniform_maximum','leading_triangular_independent','leading_triangular_maximum']
        err.append(max(np.abs(np.array([float(t[c]) for c in cols])/values-1)))
        assert err[-1]<1e-10
    print('First ties, largest amplitude error, smooth ties, largest relative slope or coefficient error',len(dt),max(dt),len(err),max(err,default=0))
if __name__=='__main__':
    brute()
    group_test()
    derivatives()
