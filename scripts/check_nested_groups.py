from pathlib import Path
import numpy as np
import csv
from scipy.io import loadmat

root = Path(__file__).resolve().parents[1]
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as f:
        return list(csv.DictReader(f))

def check(fine,parent):
    weights = np.zeros(len(parent))
    for a,b,c,d,w,_,_ in fine:
        p = np.flatnonzero((a>=parent[:,0])&(b<=parent[:,1])&(c>=parent[:,2])&(d<=parent[:,3]))
        assert len(p)==1 and w>0
        weights[p[0]]+=w
    error = np.abs(weights-parent[:,4]).sum()/weights.sum()
    assert error<=1e-12 and np.all(weights>0)
    return error

def compare(path):
    table = read(path/'order_probability.csv')
    results = {}
    for r in table:
        a,b,c,d = tuple(float(r[s]) for s in ('product_lower','product_upper','supremum_lower','supremum_upper'))
        assert b+1e-12>=c*c/2 and d+1e-12>=a
        key = (r['law'],r['epsilon'],r['builder'],r['cells'],r['hotspot'],int(r['pair_id']))
        results[key] = np.array([a,b,c,d])
    assert len(results)==152
    for (law,e,method,n,h,p),q in results.items():
        if n=='0':
            continue
        small = results[law,e,method,'2048',h,p] if n=='128' else results[law,e,'record','0',h,p]
        assert np.all(small[::2]<=q[1::2]+1e-12)
    for law in ['uniform','triangular']:
        arr = np.array([v for (l,e,m,n,h,p),v in results.items() if e=='0.001'and l==law and m=='record'])
        assert len(arr)==30
        print(law,'upper and lower estimates of largest excess in percentage points',
            100*np.max(arr[:,1]-.5*arr[:,2]**2),100*np.max(arr[:,0]-.5*arr[:,3]**2))

if __name__=='__main__':
    for method in ['geometry','decision']:
        groups = [loadmat(root/f'results/preload_analysis/archive_{method}_{budget}.mat')['G'] for budget in (128,512,2048)]
        for i,j in [(0,1),(1,2),(0,2)]:
            print(method,len(groups[i]),len(groups[j]),check(groups[j],groups[i]))
    compare(root/'results/order_probability')