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
a=pd.read_csv(pub/'vascular_donors.csv')
# The group totals are the unique sample partitions matching published modality totals.
m=pd.read_csv(raw/'ucsc4',sep='\t')
sc=[]
for cond,n,total in [('aneurysm',2,21531),('control',5,59520)]:
 sizes=m[m.Condition==cond].groupby('Sample').size().to_dict()
 matches=[s for s in itertools.combinations(sizes,n) if sum(sizes[x] for x in s)==total]
 assert len(matches)==1
 sc.extend(matches[0])
a['assay']=np.where(a['sample'].isin(sc),'cells','nuclei')
def null(x,y):
 u=np.r_[x,y];idx=np.array(list(itertools.combinations(range(len(u)),len(x))))
 z=u[idx].sum(axis=1)
 return z/len(x)-(u.sum()-z)/len(y)
out=[]
for cut in [10,30,50]:
 rows=[]
 for (g,cl),d in a[a.n>=cut].groupby(['gene','cell']):
  x=d[d.condition=='aneurysm'].percent.values;y=d[d.condition=='control'].percent.values
  if min(len(x),len(y))<3:continue
  dif=[];perms=[];counts=[]
  for assay in ('cells','nuclei'):
   b=d[d.assay==assay];p=b[b.condition=='aneurysm'].percent.values;q=b[b.condition=='control'].percent.values
   if min(len(p),len(q))==0:break
   dif.append(p.mean()-q.mean());perms.append(null(p,q));counts.append(f'{len(p)}/{len(q)}')
  if len(dif)!=2:continue
  r=(perms[0][:,None]+perms[1][None,:])/2
  pval=(abs(r)>=abs(np.mean(dif))-1e-10).mean()
  loo=[np.delete(x,i).mean()-y.mean() for i in range(len(x))]+[x.mean()-np.delete(y,i).mean() for i in range(len(y))]
  rows.append(dict(gene=g,cell=cl,minimum=cut,cells_n=counts[0],nuclei_n=counts[1],cells_diff=dif[0],nuclei_diff=dif[1],blocked_diff=np.mean(dif),P=pval,pooled_loo_low=min(loo),pooled_loo_high=max(loo)))
 out.append(bh(pd.DataFrame(rows)))
t=save(pd.concat(out),'vascular_sensitivity')
print(t[((t.cell=='Smooth muscle')&(t.gene=='CFDP1'))|((t.cell=='Endothelial')&(t.gene=='BCAR1'))].round(4).to_string(index=False))
