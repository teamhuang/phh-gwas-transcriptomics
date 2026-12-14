from pathlib import Path
import pandas as pd, numpy as np, json, itertools, math, csv, gzip, zlib, subprocess, sys, hashlib
from scipy import stats
from statsmodels.stats.multitest import multipletests
pub=Path(__file__).resolve().parent
raw=pub.parent/'inputs'
raw.mkdir(exist_ok=True)
genes=['CFDP1','RP11-252K23.2','BCAR1','GCAT','TRIOBP']
ids=['ENSG00000153774','ENSG00000261783','ENSG00000050820','ENSG00000100116','ENSG00000100106']
alias=dict(zip(genes,['CFDP1','AC009054.2','BCAR1','GCAT','TRIOBP']))
def save(rows,f):
 t=pd.DataFrame(rows); t.to_csv(pub/(f+'.csv'),index=False,float_format='%.10g',lineterminator='\n')
 return t
def bh(t):
 t['q']=np.nan;b=t.P.notna()
 if b.any():t.loc[b,'q']=multipletests(t.loc[b,'P'],method='fdr_bh')[1]
 return t
url='https://cells.ucsc.edu/brain-aneur/atlas/'
def request(name,fn,offset=None):
 p=raw/fn
 if not p.exists():
  args=['curl','-fsSL','--retry','4',url+name,'-o',str(p)]
  if offset:
   start,n=offset;args+=['-r',f'{start}-{start+n-1}','--max-filesize',str(n)]
  subprocess.run(args,check=True)
 return p.read_bytes()
index=json.loads(request('exprMatrix.json','ucsc3'))
meta=pd.read_csv(raw/'ucsc4',sep='\t') if (raw/'ucsc4').exists() else pd.read_csv(__import__('io').BytesIO(request('meta.tsv','ucsc4')),sep='\t')
assert json.loads(request('dataset.json','atlasjson'))['matrixArrType']=='Uint32' and len(meta)==100409
groups={'SMC':'Smooth muscle','EC':'Endothelial','FB':'Fibroblast'}
rows=[];tests=[]
for g,k in alias.items():
 data=zlib.decompress(request('exprMatrix.bin','brain_'+k,index[k]))
 n=int.from_bytes(data[:2],'little')
 assert data[2:2+n].decode()==k
 x=np.frombuffer(data,offset=2+n,dtype='<u4')
 assert len(x)==len(meta) and x.max()<100000
 meta[g]=x
 for cl,label in groups.items():
  sub=meta.loc[meta.Annotations==cl]
  m=sub.groupby(['Condition','Sample'])[g].agg(n='size',detected=lambda z:(z>0).sum(),count='sum').reset_index()
  m['percent']=100*m.detected/m.n
  for r in m.itertuples():
   rows.append(dict(gene=g,cell=label,condition=r.Condition,sample=r.Sample,n=r.n,detected=r.detected,percent=r.percent))
  m=m[m.n>=30]
  a=m.loc[m.Condition=='aneurysm','percent'].values;b=m.loc[m.Condition=='control','percent'].values
  p=np.nan;delta=np.nan
  if min(len(a),len(b))>=3:
   delta=a.mean()-b.mean();u=np.r_[a,b];idx=np.array(list(itertools.combinations(range(len(u)),len(a))))
   z=u[idx].sum(axis=1);null=z/len(a)-(u.sum()-z)/len(b)
   p=(np.abs(null)>=abs(delta)-1e-10).mean()
  tests.append(dict(gene=g,cell=label,aneurysm_n=len(a),control_n=len(b),aneurysm_pct=a.mean() if len(a) else np.nan,control_pct=b.mean() if len(b) else np.nan,diff_pp=delta,P=p))
save(rows,'vascular_donors');t=save(bh(pd.DataFrame(tests)),'vascular_results')
print(t.round(4).to_string(index=False))
