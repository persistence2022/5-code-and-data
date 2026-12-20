from pathlib import Path
import argparse,csv,json,hashlib,math,sys,platform
import numpy as np

parser=argparse.ArgumentParser()
parser.add_argument('--root',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
root=args.root.resolve();out=args.output.resolve()
assert root.is_dir()and not out.exists()
assert not out.is_relative_to(root/'data')
out.mkdir(parents=True)
hashes={}
def load(rel):
    data=(root/rel).read_bytes();hashes[rel]=hashlib.sha256(data).hexdigest();return data
def rows(rel):return list(csv.DictReader(load(rel).decode('utf-8-sig').splitlines()))
meta=json.loads(load('data/source_metadata.json'))
shape=json.loads(load('data/original_cycles_shape.json'))
cycles=np.frombuffer(load('data/original_cycles.bin'),dtype='<f8').reshape(shape)
production=rows('results/slope_allocation/mechanism_summary.csv')
attribution=rows('results/slope_allocation/interval_attribution.csv')
curves=[meta['curves'][k-1]for k in meta['pre']]
lower,upper,weight=cycles.T
knee=90*.2**(1/3)
nodes=np.array([-math.sqrt(3/5),0,math.sqrt(3/5)])
quad_weight=np.array([5/9,8/9,5/9])
tolerance=1e-10
def model(c):
    x=np.asarray(c['x'],dtype=float)
    y=np.asarray(c['y'],dtype=float)*np.sign(c['y'][-1]-c['y'][0])*c['stressFactor']
    return x,y
def ranges(x,y):
    result=np.zeros_like(lower)
    for a,b,s in zip(x[:-1],x[1:],np.diff(y)/np.diff(x)):
        result+=s*np.maximum(0,np.minimum(upper,b)-np.maximum(lower,a))
    return result
def phi(x):
    q=x/knee
    return 1e-7*np.where(q<1,q**5,q**3)
def derivative(x):
    q=x/knee
    return 1e-7/knee*np.where(q<1,5*q**4,3*q**2)
def total(a):return math.fsum(a.tolist())
def secants(a,b):
    lo=np.minimum(a,b);hi=np.maximum(a,b);result=np.zeros_like(a)
    equal=hi==lo;result[equal]=derivative(lo[equal])
    for left,right in [(lo,np.minimum(hi,knee)),(np.maximum(lo,knee),hi)]:
        use=(~equal)&(right>left)
        midpoint=(left[use]+right[use])/2;half=(right[use]-left[use])/2
        result[use]+=half*np.sum(quad_weight[:,None]*derivative(midpoint[None,:]+nodes[:,None]*half[None,:]),axis=0)/(hi[use]-lo[use])
    return result
test_a=np.array([0.,10.,60.,knee/2,knee,1e-5])
test_b=np.array([1.,20.,80.,1.5*knee,knee,2e-5])
expected=np.zeros_like(test_a)
distinct=test_a!=test_b
expected[distinct]=(phi(test_b[distinct])-phi(test_a[distinct]))/(test_b[distinct]-test_a[distinct])
expected[~distinct]=derivative(test_a[~distinct])
test_error=np.max(np.abs(secants(test_a,test_b)-expected)/np.maximum(np.abs(expected),np.finfo(float).tiny))
assert test_error<1e-12
states=[];intervals=[]
for A in curves:
    B=next(c for c in curves if c['hotspot']==A['hotspot']and c['preload']==1)
    xa,ya=model(A);xb,yb=model(B)
    ra=ranges(xa,ya);rb=ranges(xb,yb)
    assert np.all(ra>=0)and np.all(rb>=0)
    da=total(weight*phi(ra));db=total(weight*phi(rb));scale=da+db
    point_contrast=total(weight*(phi(ra)-phi(rb)))
    secant=secants(ra,rb);assert np.all(secant>=0)
    knots=np.union1d(xa,xb)
    sa=np.diff(np.interp(knots,xa,ya))/np.diff(knots)
    sb=np.diff(np.interp(knots,xb,yb))/np.diff(knots)
    contributions=[]
    for j,(left,right)in enumerate(zip(knots[:-1],knots[1:]),1):
        overlap=np.maximum(0,np.minimum(upper,right)-np.maximum(lower,left))
        sensitivity=total(weight*secant*overlap)
        contribution=(sa[j-1]-sb[j-1])*sensitivity
        contributions.append(contribution)
        p=next(r for r in attribution if r['hotspot']==A['hotspot']and float(r['beta_A'])==A['preload']and int(r['interval'])==j)
        error=abs(contribution-float(p['damage_contribution']))/scale
        intervals.append({'hotspot':A['hotspot'],'beta_A':A['preload'],'beta_B':1,'interval':j,'lower_moment':left,'upper_moment':right,'gauss_sensitivity':sensitivity,'gauss_contribution':contribution,'production_contribution':float(p['damage_contribution']),'normalized_difference':error,'passed':error<=tolerance})
    aggregate=math.fsum(contributions)
    p=next(r for r in production if r['hotspot']==A['hotspot']and float(r['beta_A'])==A['preload'])
    individual_error=max(abs(da-float(p['damage_A'])),abs(db-float(p['damage_B'])))/scale
    contrast_error=abs(point_contrast-float(p['direct_difference']))/scale
    reconstruction=abs(aggregate-point_contrast)/scale
    difference_reconstruction=abs(aggregate-(da-db))/scale
    own=[r for r in intervals if r['hotspot']==A['hotspot']and r['beta_A']==A['preload']]
    interval_error=max(r['normalized_difference']for r in own)
    states.append({'hotspot':A['hotspot'],'beta_A':A['preload'],'beta_B':1,'damage_A':da,'damage_B':db,'pointwise_weighted_contrast':point_contrast,'difference_of_summed_damages':da-db,'gauss_allocation_sum':aggregate,'normalization_DA_plus_DB':scale,'reconstruction_vs_pointwise_contrast':reconstruction,'reconstruction_vs_difference_of_sums':difference_reconstruction,'maximum_interval_discrepancy':interval_error,'individual_damage_discrepancy':individual_error,'production_direct_contrast_discrepancy':contrast_error,'passed':max(reconstruction,difference_reconstruction,interval_error,individual_error,contrast_error)<=tolerance})
for name,data in [('gauss_states.csv',states),('gauss_intervals.csv',intervals)]:
    with(out/name).open('w',encoding='utf8',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=data[0]);writer.writeheader();writer.writerows(data)
summary={'python':sys.version,'numpy':np.__version__,'platform':platform.platform(),'source_states':len(states),'interval_contributions':len(intervals),'cycle_rows':len(cycles),'tolerance':tolerance,'normalization':'Independent damage_A + damage_B','maximum_reconstruction_vs_pointwise_contrast':max(r['reconstruction_vs_pointwise_contrast']for r in states),'maximum_reconstruction_vs_difference_of_sums':max(r['reconstruction_vs_difference_of_sums']for r in states),'maximum_interval_discrepancy':max(r['maximum_interval_discrepancy']for r in states),'maximum_individual_damage_discrepancy':max(r['individual_damage_discrepancy']for r in states),'maximum_production_direct_contrast_discrepancy':max(r['production_direct_contrast_discrepancy']for r in states),'passed':all(r['passed']for r in states)and all(r['passed']for r in intervals),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
summary['small_example_cases']=len(test_a)
summary['small_example_maximum_relative_secant_error']=float(test_error)
for rel,h in hashes.items():assert hashlib.sha256((root/rel).read_bytes()).hexdigest()==h
assert len(states)==12 and len(intervals)==360 and summary['passed']
(out/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
(out/'input_sha256.json').write_text(json.dumps(hashes,indent=2),encoding='utf8')
print(json.dumps(summary,indent=2))
