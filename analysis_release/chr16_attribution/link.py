"""MR-link-2 sensitivity. Install the dependencies specified by the upstream project."""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib,requests,os
from scipy.stats import norm
tool=Path('inputs/tool.py')
sha='94e50561fb6b96dab21a8e1dee10e6779d523348'
if not tool.exists():
 res=requests.get('https://raw.githubusercontent.com/adriaan-vd-graaf/mrlink2/'+sha+'/mr_link_2_standalone.py',timeout=60)
 res.raise_for_status();tool.write_bytes(res.content)
assert hashlib.sha256(tool.read_bytes()).hexdigest()=='97a0ed601e485b09b3270fdc4510fc9e032b68462375da295829ffc9ffde5c7f'
sys.path[:0]=['inputs/packages','inputs']
from tool import mr_link2
from threadpoolctl import threadpool_limits
e=pd.read_csv('inputs/aligned.csv')
Z=np.load('inputs/Z.npy')

e=e[(e.pos-75482384).abs().le(250000)&e.fr.between(.05,.95)&e.af_alt.between(.05,.95)&e.fe.between(.05,.95)]
genes=['CFDP1','BCAR1','RP11-252K23.2']
u=e[e.gene.isin(genes)].groupby('idx').size()
v=e[e.idx.isin(u[u==3].index)&e.gene.isin(genes)].drop_duplicates('idx').sort_values('pos')
idx=[]
for i in v.idx:
 if not idx or np.abs(Z[idx]@Z[i]).max()<.95:idx.append(i)
v=v.set_index('idx').loc[idx]
R=Z[idx]@Z[idx].T
# Finnish LD is sparse, so used for instrument checks rather than eigendecomposition.
nx=31684;ny=4/(1/4180+1/450276)
rows=[]
with threadpool_limits(limits=1):
 lam,V=np.linalg.eigh(R)
 for g in genes:
  a=e[e.gene==g].set_index('idx').loc[idx]
  for size,n in [('effective',ny),('total',454456)]:
   zx=(a.bx/a.SE).values;zy=(a.beta/a.sebeta).values
   x=zx/np.sqrt(nx+zx**2);y=zy/np.sqrt(n+zy**2)
   def start(z,b,N):
    k=[]
    for j in np.argsort(-np.abs(z)):
     if 2*norm.sf(abs(z[j]))<5e-6 and (not k or abs(R[j,k]).max()<.1):k.append(j)
    return len(z)/max(np.sum(b[k]**2-1/N),.0001)
   for frac in [.99,.95]:
    j=np.searchsorted(lam[::-1].cumsum()/lam.sum(),frac)+1
    fit=mr_link2(lam[-j:],V[:,-j:],x,y,nx,n,start(zx,x,nx),start(zy,y,n))
    rows.append(dict(gene=g,scale=size,n_outcome=n,snps=len(a),fraction=frac,components=j,**fit))
    print(g,size,frac,len(a),j,fit['alpha'],fit['p(alpha)'],fit['optim_ha_success'],fit['optim_alpha_h0_success'],flush=True)
pd.DataFrame(rows).drop(columns='function_time',errors='ignore').to_csv('analysis/mrlink.csv',index=False)
