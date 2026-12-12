"""Recalculate the primary cis-MR screen from the supplied harmonised instrument records."""
from pathlib import Path
import csv, math, collections
root=Path(__file__).resolve().parent
def read(name):
    with (root/'results'/'23_scale_audit_815'/name).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
groups=collections.defaultdict(list)
for r in read('iv_815_raw_effects.csv'):
    if r['scale_available'].lower()=='true' and r['palindrome'].lower()=='false':
        groups[r['gene'],r['outcome_set']].append(r)
results=[]
for ref in read('mr_815_raw_scale_mre.csv'):
    if ref['raw_scale_available']!='True':continue
    rows=groups[ref['gene'],ref['outcome_set']]
    assert len(rows)==int(ref['n_iv_qc'])
    x=[float(r['raw_beta.exposure']) for r in rows];y=[float(r['beta.outcome']) for r in rows];sy=[float(r['se.outcome']) for r in rows]
    den=sum((a/s)**2 for a,s in zip(x,sy));b=sum(a*c/s**2 for a,c,s in zip(x,y,sy))/den
    q=sum(((c-a*b)/s)**2 for a,c,s in zip(x,y,sy))
    se=math.sqrt((max(1,q/(len(x)-1)) if len(x)>1 else 1)/den)
    p=math.erfc(abs(b/se)/math.sqrt(2));assert math.isclose(b,float(ref['raw_b']),abs_tol=2e-7,rel_tol=2e-7)
    assert math.isclose(se,float(ref['raw_se']),rel_tol=2e-7)
    results.append([ref['gene'],ref['outcome_set'],b,se,p,0,float(ref['raw_fdr'])])
results.sort(key=lambda r:r[4]);n=len(results);prev=1
for i in range(n-1,-1,-1):
    r=results[i];prev=min(prev,r[4]*n/(i+1));r[5]=prev
    assert math.isclose(prev,r[6],abs_tol=2e-7)
assert n==810 and sum(r[5]<.05 for r in results)==4
print('Verified 810 primary estimates and adjusted P values; four q < 0.05.')
for r in results[:4]: print(r[:2],r[5])

