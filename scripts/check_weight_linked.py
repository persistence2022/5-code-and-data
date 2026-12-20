from pathlib import Path
import numpy as np
import sys,csv,re
from scipy.io import loadmat
from scipy.sparse import csr_matrix
from check_weight_assignment import base,wt,choice,cy,caseid,dmg,a0,data,rd
folder=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else base/'results/weight_linked'
main=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else base/'results/preload_analysis'
thr=Path(sys.argv[3]).resolve() if len(sys.argv)>3 else base/'results/threshold_decisions'
scale=1e-10
arguments={}
for k in data['pre']:
    c=data['curves'][k-1]
    arguments[(c['hotspot'],c['preload'])]=np.array(c['x']),np.array(c['y'])*c['stressFactor']
tall=rd(folder/'linked_thresholds.csv')
values={(q['case_id'],float(q['threshold_pct']),q['assignment']):q for q in tall}
assert len(values)==len(tall)==2184
raw=[r for r in rd(thr/'threshold_comparison.csv')if r['method']=='sharp']
prior={(q['case_id'],float(q['threshold_pct']),q['construction']):q for q in raw}
assert len(prior)==1092
rc=[];blocklist=[]
for ids,w in choice:
    blocklist.append(np.array(ids))
    rc.append(w)
z1=np.array([x[0] for x in blocklist if len(x)==1])
z6=np.array([x for x in blocklist if len(x)==6])
perms=np.array([x for x in rc if len(x)==720])
assert z6.shape==(56,6) and perms.shape==(56,720,6)
def eval_perm(Z):
    score=np.matmul(perms,Z[z6])
    lo=score.min(axis=1).sum(axis=0)
    hi=score.max(axis=1).sum(axis=0)
    return np.array([lo[0],hi[1],lo[2],hi[3],lo[4]])+wt[z1,0]@Z[z1]
def arrays(G,key):
    lab=np.fromfile(folder/(key+'.bin'),dtype='<u4').astype(int)-1
    assert lab.size==len(cy) and len(np.unique(lab))==len(G)
    assert lab.min()==0 and lab.max()==len(G)-1
    for col in range(2):
        assert np.all((cy[:,col]>=G[lab,2*col])&(cy[:,col]<=G[lab,2*col+1]))
    mat=csr_matrix((cy[:,2],(caseid,lab)),shape=(342,len(G)))
    mass=mat.T@wt[:,0]
    gap=np.max(abs(mass/G[:,4]-1))
    assert gap<=1e-12
    nominal=mat.sum(axis=1).A.ravel()
    assert np.array_equal(nominal,np.bincount(caseid,weights=cy[:,2]))
    return mat,gap
def powers(q,G):
    x,y=arguments[q]
    a,b,c,d=np.interp(G[:,:4],x,y).T
    def fatigue(s):
        return np.minimum((s/90)**3/2e6,(s/(90/np.cbrt(5.)))**5/1e7)
    return fatigue(np.maximum(b-c,0)),fatigue(a-d)
def label(lo,hi):
    return int(lo>0)-int(hi<0)
def run():
    norm=gap=prior_err=0.; count=0
    keys={i[0].rsplit('_h',1)[0] for i in values}
    assert len(keys)==7
    for key in sorted(keys):
        group={k[0] for k in values if k[0].startswith(key+'_')}
        sample=next(iter(group))
        G=loadmat(main/('case_'+sample+'.mat'),variable_names=['G'])['G']
        mat,err=arrays(G,key)
        gap=max(gap,err)
        for case in sorted(group):
            f=loadmat(main/('case_'+case+'.mat'),simplify_cells=True,variable_names=['lo','hi','G'])
            assert np.array_equal(f['G'],G)
            for pct in (-.5,0.,.5):
                tau=pct/100
                u=values[(case,pct,'average')]
                a,b=[(u['hotspot'],float(u[z])) for z in ('beta_A','beta_B')]
                maxA=powers(a,G)[1];minB,maxB=powers(b,G)
                if pct:
                    form=loadmat(thr/('local_%s_threshold_%+d.mat'%(case,int(pct*100))),simplify_cells=True,variable_names=['lo','hi'])
                else:
                    form=f
                eta=64*np.spacing(1.)*(len(G)+100)
                pad=eta*(maxA+(1+tau)*maxB)
                pad0=eta*(maxA+maxB)
                Z=mat@np.column_stack((form['lo']-pad,form['hi']+pad,f['lo']-np.maximum(tau*minB,tau*maxB)-pad0,f['hi']-np.minimum(tau*minB,tau*maxB)+pad0,minB))
                candidates=np.vstack((wt.T@Z,eval_perm(Z)))
                target=wt.T@(dmg(a,1)-(1+tau)*dmg(b,1))
                sc=float(u['scale'])
                for ix,k in enumerate(('average','text','workbook','permutation')):
                    row=values[(case,pct,k)]
                    tag=['direct_lower','direct_upper','combined_lower','combined_upper','reference_lower']
                    v=np.array([float(row[s])for s in tag])
                    norm=max(norm,np.max(abs(v-candidates[ix]))/sc)
                    assert label(*v[:2])==int(row['direct_sign']) and label(*v[2:4])==int(row['combined_sign'])
                    assert v[4]>0 and v[0]>=v[2]-scale*sc and v[1]<=v[3]+scale*sc
                    assert v[0]<=v[1]+scale*sc and np.min(abs(v[:4]))>scale*sc
                    if ix<3:
                        assert v[0]-scale*sc<=target[ix]<=v[1]+scale*sc
                    if ix==0:
                        for j,t in enumerate(('direct_functional','separate_combination')):
                            r=prior[(case,pct,t)]
                            prior_err=max(prior_err,abs(float(r['lower'])-v[2*j])/sc,abs(float(r['upper'])-v[2*j+1])/sc)
                            assert abs(label(*v[2*j:2*j+2]))==int(r['resolved'])
                    count+=1
    assert count==2184 and max(norm,prior_err)<=scale
    print('rows, group permutations per query, maximum relative mass discrepancy, normalized endpoint discrepancy, original endpoint discrepancy',count,56*720+6,gap,norm,prior_err)
if __name__=='__main__':
    run()
