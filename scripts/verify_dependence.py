from pathlib import Path
import sys,csv,json,math
from collections import Counter
import numpy as np
P=Path(__file__).resolve().parents[1]
data=P/'data'
m=json.loads((data/'source_metadata.json').read_text('utf8'))
u,v,w=np.fromfile(data/'original_cycles.bin',dtype='<f8').reshape(-1,3).T
assert len(u)==181009 and np.all(v>=u) and np.all(w>=0)
e0=0.001
tol=1e-10
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def phi(r):
    return np.minimum((r/90)**3/2e6,(r/(90*np.cbrt(0.2)))**5/1e7)
rr={}
for i,k in enumerate(m['pre'],1):
    q=m['curves'][k-1]
    x=np.array(q['x'])
    assert min(u)>=min(x) and max(v)<=max(x)
    y=np.array(q['y'])*q['stressFactor']
    rr[i]=np.abs(np.interp(v,x,y)-np.interp(u,x,y))
cache={}
def d(i,s):
    if (i,s) not in cache:cache[i,s]=math.fsum(w*phi(rr[i]*s))
    return cache[i,s]
def grid(i,amplitude,intervals):
    x=np.linspace(1-amplitude,1+amplitude,intervals+1)
    r=rr[i]
    z=r/(90*np.cbrt(0.2))
    left=z*x[-1]<1
    right=z*x[0]>=1
    middle=~(left|right)
    a=math.fsum(w[left]*z[left]**5)/1e7
    b=math.fsum(w[right]*(r[right]/90)**3)/2e6
    return a*x**5+b*x**3+phi(x[:,None]*r[middle][None,:])@w[middle]
tests={e0:1024,0.01:4096}
grids={e:{i:grid(i,e,n)for i in rr}for e,n in tests.items()}
S=P/'extensions/scale_robustness/results/scale_sensitivity'
ref=read(S/'scale_margins.csv')
old={(int(x['pair_id']),float(x['epsilon'])):x for x in read(S/'scale_grid.csv')}
file=Path(sys.argv[1])if len(sys.argv)>1 else P/'results/scale_dependence/scale_dependence.csv'
rows=read(file)
assert len(rows)==len(old)==240 and len(ref)==30
assert {(int(r['pair_id']),float(r['epsilon']))for r in rows}==set(old)
errs=[];counts=Counter();sep=[];brackets=0
for z in ref:
    i,j=int(z['A_index']),int(z['B_index'])
    if int(z['sign'])<0:i,j=j,i
    a,b=float(z['epsilon_lower']),float(z['epsilon_upper'])
    assert d(i,1-a)>d(j,1+a) and d(i,1-b)<=d(j,1+b)
    brackets+=1
for r in rows:
    k,e=int(r['pair_id']),float(r['epsilon'])
    t=ref[k-1];o=old[k,e];i,j=int(t['A_index']),int(t['B_index'])
    assert t['hotspot']==r['hotspot'] and all(float(t[h])==float(r[h]) for h in ['beta_A','beta_B'])
    nom=d(j,1)
    a,b=1-e,1+e
    lo=(d(i,a)-d(j,b))/nom;hi=(d(i,b)-d(j,a))/nom
    errs.extend([abs(lo-float(o['lower'])/nom),abs(hi-float(o['upper'])/nom)])
    for lab,y in zip(['free_min_pct','free_max_pct','nominal_pct'],[lo,hi,d(i,1)/nom-1]):
        errs.append(abs(float(r[lab])/100-y))
    for lab in ['min','max']:
        s=float(r['scale_at_'+lab])
        assert a-1e-14<=s<=b+1e-14
        errs.append(abs((d(i,s)-d(j,s))/nom-float(r['common_'+lab+'_pct'])/100))
    l,h=[float(r[q])/100 for q in ('common_min_pct','common_max_pct')]
    assert lo-tol<=l<=h+tol and h<=hi+tol and min(map(abs,[l,h,lo,hi]))>tol
    for name,s1,s2 in [('common',l,h),('free',lo,hi)]:
        sign=int(s1>0)-int(s2<0)
        assert (not sign or sign==int(t['sign'])) and abs(sign)==int(r[name+'_resolved'])
        counts[e,name]+=abs(sign)
    if e in tests:
        g=grids[e]
        left=np.min(g[i][:-1]-g[j][1:])/nom
        right=np.max(g[i][1:]-g[j][:-1])/nom
        assert left<=l+tol and right>=h-tol and max(left,-right)>tol
        sep.append((e,k,max(left,-right)))
        assert max(left,-right)>tol and int(left>0)-int(right<0)==int(t["sign"])
assert len(sep)==30*len(tests) and max(errs)<tol
print(json.dumps(dict(rows=len(rows),root_brackets=brackets,max_scaled_error=max(errs),tolerance=tol,independent_enclosures=[dict(amplitude=e,segments=n,pairs=sum(z[0]==e for z in sep),minimum_normalized_separation=min(z[2] for z in sep if z[0]==e)) for e,n in tests.items()],counts=[dict(amplitude=e,common=counts[e,'common'],free=counts[e,'free'])for e in sorted(set(t[0]for t in counts))]),indent=2))

