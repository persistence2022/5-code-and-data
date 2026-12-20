from pathlib import Path
import argparse, csv, hashlib, json, sys, platform
from collections import defaultdict, Counter
import numpy as np

parser=argparse.ArgumentParser()
parser.add_argument('--root',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
ROOT=args.root.resolve()
OUT=args.output.resolve()
assert ROOT.is_dir() and OUT.is_dir() and not OUT.is_relative_to(ROOT/'data')
used={}
def read(rel):
    p=ROOT/rel
    b=p.read_bytes()
    used[rel]=hashlib.sha256(b).hexdigest()
    return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
def loadjson(rel):
    p=ROOT/rel;b=p.read_bytes();used[rel]=hashlib.sha256(b).hexdigest();return json.loads(b.decode('utf-8-sig'))
def f(r,k):return float(r[k])
def write(name,rows):
    with (OUT/name).open('w',encoding='utf8',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def flag(r,k):return r[k].lower() in ('1','true')

future='extensions/future_response/results/'
query=read(future+'response_updates/query_results.csv')
point=read(future+'response_updates/point_results.csv')
times=read(future+'query_timing/timing_summary.csv')
archives=read(future+'response_updates/frozen_archives.csv')
distinct={}
for r in query:
    key=(r['case_id'],r['threshold_pct'])
    vals=tuple(r[x] for x in ['direct_H','fixed_K2_H','rebuilt_H','K2_sign_mismatch','is_control'])
    if key in distinct:assert vals==distinct[key][1]
    else:distinct[key]=(r,vals)
assert len(query)==360 and len(distinct)==60
new=[r for r,v in distinct.values() if not flag(r,'is_control')]
assert len(new)==48
new_direct=np.array([f(r,'direct_H') for r in new]);new_k2=np.array([f(r,'fixed_K2_H') for r in new])
assert np.all(np.sign(new_direct)==np.sign(new_k2))
summary={
 'future':{'response_pairs':len(point),'new_response_pairs':sum(not flag(r,'is_control') for r in point),'all_distinct_thresholds':len(distinct),'new_distinct_thresholds':len(new),'fixed_K2_wrong_signs_new':int(np.sum(np.sign(new_direct)!=np.sign(new_k2))),'new_K2_max_contrast_error_pp':max(abs(f(r,'K2_contrast_error_pp')) for r in point if not flag(r,'is_control')),'minimum_new_threshold_distance_pp':min(abs(f(r,'direct_H_over_DB'))*100 for r in new)},
 'sampling':'Deterministic task counts on related cases from one structural source. No binomial confidence interval or independent-sample hypothesis test.'}
tr={r['method']:r for r in times}
comparisons=[]
for a in archives:
    key=a['builder']+'_'+a['cells'];rs=[r for r in query if r['builder']==a['builder'] and r['cells']==a['cells'] and not flag(r,'is_control')]
    comparisons.append(dict(method=key,new_tasks=len(rs),resolved=sum(flag(r,'resolved') for r in rs),wrong_resolved_signs=sum(flag(r,'resolved') and not flag(r,'resolved_sign_agrees') for r in rs),median_full_suite_seconds=f(tr[key],'median_seconds'),median_time_ratio_to_direct=f(tr[key],'median_seconds')/f(tr['direct'],'median_seconds'),median_time_ratio_to_fixed_K2=f(tr[key],'median_seconds')/f(tr['fixed_K2'],'median_seconds'),mass_support_payload_bytes=int(a['mass_support_bytes']),stored_array_bytes=int(a['stored_array_bytes'])))
write('future_comparison.csv',comparisons)
summary['future']['full_suite_timing_scope']='20 response pairs and 60 threshold tasks, seven resident repetitions with cyclic method order after warm-up.'
summary['future']['direct_seconds']=f(tr['direct'],'median_seconds')
summary['future']['fixed_K2_seconds']=f(tr['fixed_K2'],'median_seconds')
summary['future']['rebuild_with_source_read_seconds']=f(tr['rebuild_with_read'],'median_seconds')
summary['future']['rebuilt_query_seconds']=f(tr['rebuilt_query'],'median_seconds')

threshold=read('results/threshold_decisions/threshold_comparison.csv')
sharp=[r for r in threshold if r['method']=='sharp'];pairs=defaultdict(dict)
for r in sharp:pairs[r['case_id'],r['threshold_pct']][r['construction']]=r
assert len(pairs)==546 and all(len(x)==2 for x in pairs.values())
paired=[]
for (case,tau),p in pairs.items():
    a=p['direct_functional'];b=p['separate_combination'];ar=flag(a,'resolved');br=flag(b,'resolved')
    parts=case.split('_');archive='_'.join(parts[:2]);builder=parts[0]
    paired.append(dict(case_id=case,hotspot=a['hotspot'],beta_A=f(a,'beta_A'),beta_B=f(a,'beta_B'),threshold_pct=float(tau),archive=archive,builder=builder,cells=int(a['boxes']),direct_resolved=ar,separate_resolved=br,gain=ar and not br,loss=br and not ar,direct_width_over_DB=f(a,'width_over_DB'),separate_width_over_DB=f(b,'width_over_DB')))
write('threshold_task_comparison.csv',paired)
agg=[]
for group in ['all','archive','hotspot','threshold_pct']:
    groups=defaultdict(list)
    for r in paired:groups[str(r[group]) if group!='all' else 'all'].append(r)
    for val,rs in groups.items():
        agg.append(dict(group=group,value=val,tasks=len(rs),direct_resolved=sum(x['direct_resolved'] for x in rs),separate_resolved=sum(x['separate_resolved'] for x in rs),gains=sum(x['gain'] for x in rs),losses=sum(x['loss'] for x in rs)))
write('threshold_group_comparison.csv',agg)
summary['threshold']=agg[0]|{'physical_structure_sources':1,'distinct_hotspot_preload_pairs':len(set((r['hotspot'],r['beta_A'],r['beta_B'])for r in paired)),'distinct_hotspot_pair_thresholds_without_archive_repeats':len(set((r['hotspot'],r['beta_A'],r['beta_B'],r['threshold_pct'])for r in paired))}

margins=read('extensions/scale_robustness/results/scale_sensitivity/scale_margins.csv')
summary['scale_margins']={'pair_comparisons':len(margins),'minimum_pct':min(f(r,'upper_margin_pct')for r in margins),'maximum_pct':max(f(r,'upper_margin_pct')for r in margins),'median_pct':float(np.median([f(r,'upper_margin_pct')for r in margins])),'below_0p01_pct':sum(f(r,'upper_margin_pct')<.01 for r in margins),'below_0p05_pct':sum(f(r,'upper_margin_pct')<.05 for r in margins),'below_0p1_pct':sum(f(r,'upper_margin_pct')<.1 for r in margins)}

meta=loadjson('data/source_metadata.json');shape=loadjson('data/original_cycles_shape.json')
path=ROOT/'data/original_cycles.bin';used['data/original_cycles.bin']=hashlib.sha256(path.read_bytes()).hexdigest()
cy=np.fromfile(path,dtype='<f8').reshape(shape)
knee=90*.2**(1/3)
def damage(c,s):
    x=np.array(c['x']);y=np.array(c['y'])*np.sign(c['y'][-1]-c['y'][0])*c['stressFactor']*s
    r=np.interp(cy[:,1],x,y)-np.interp(cy[:,0],x,y)
    phi=np.where(r<knee,(r/knee)**5/1e7,(r/90)**3/2e6)
    return np.dot(cy[:,2],phi)
joint=list(csv.DictReader((OUT/'joint_information_scale.csv').open()))
checks=[]
for h in ['TC1-18','TC2-18']:
    curves=[meta['curves'][i-1] for i in meta['pre']]
    A=next(c for c in curves if c['hotspot']==h and c['preload']==.5)
    B=next(c for c in curves if c['hotspot']==h and c['preload']==1)
    da=damage(A,1);db=damage(B,1)
    for eps in [0,.0005,.001]:
        lo=100*(damage(A,1-eps)-damage(B,1+eps))/db;hi=100*(damage(A,1+eps)-damage(B,1-eps))/db
        rows=[r for r in joint if r['hotspot']==h and f(r,'epsilon')==eps]
        error=max(max(abs(lo-f(r,'full_measure_lower_pct_DB')),abs(hi-f(r,'full_measure_upper_pct_DB')))/100*db/(da+db) for r in rows)
        assert error<=1e-10
        checks.append(dict(hotspot=h,epsilon=eps,lower_pct_DB=lo,upper_pct_DB=hi,maximum_matlab_normalized_discrepancy=error))
write('joint_independent_direct_check.csv',checks)
summary['joint_crosscheck']={'python':sys.version,'numpy':np.__version__,'passed':True,'max_normalized_discrepancy':max(r['maximum_matlab_normalized_discrepancy'] for r in checks)}
for rel,h in used.items():assert hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()==h
(OUT/'input_sha256.json').write_text(json.dumps(used,indent=2),encoding='utf8')
(OUT/'reassessment_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
