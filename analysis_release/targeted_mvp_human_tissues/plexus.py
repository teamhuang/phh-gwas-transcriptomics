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
from scipy.io import mmread
markers={'Epithelium':'AQP1 TTR KRT8 KRT18 CLIC6 OTX2 FOLR1 SLC4A10','Endothelium':'CLDN5 PECAM1 EMCN KDR FLT1 VWF RAMP2 ESAM','Stroma':'COL1A1 COL1A2 DCN LUM COL3A1 COL6A1 PDGFRA COL6A2','Immune':'PTPRC AIF1 LST1 TYROBP FCER1G C1QA CSF1R CD74','Mural':'PDGFRB RGS5 ABCC9 KCNJ8 CSPG4 ACTA2 TAGLN MYH11'}
rows=[];qc=[]
for i in range(1,9):
 f=raw/f'cp{i}.mtx.gz'
 features=pd.read_csv(raw/f'cp{i}.genes.gz',sep='\t',header=None)
 with gzip.open(f,'rb') as z:x=mmread(z).tocsr()
 assert x.shape[0]==len(features)
 a=dict(zip(features[1],features.index));idx=dict(zip(features[0].str.split('.').str[0],features.index))
 n=np.asarray(x.sum(axis=0)).ravel();ng=x.getnnz(axis=0)
 mt=np.asarray(x[features[1].str.startswith('MT-').values,:].sum(axis=0)).ravel()
 ok=(ng>=200)&(ng<=6000)&(mt/np.maximum(1,n)<.2)
 scores=np.stack([x[[a[k] for k in v.split() if k in a],:].getnnz(axis=0) for v in markers.values()])
 top=scores.max(axis=0)
 unique=(scores==top).sum(axis=0)==1
 target=np.stack([x[idx[g],:].toarray().ravel() if g in idx else np.full(len(n),np.nan) for g in ids])
 for minimum in [2,3]:
  assigned=ok&unique&(top>=minimum)
  ep=assigned&(scores.argmax(axis=0)==0);other=assigned&~ep
  qc.append(dict(donor=i,minimum=minimum,all=len(n),qc=ok.sum(),ep=ep.sum(),other=other.sum(),unassigned=(ok&~assigned).sum(),ep_median_umi=np.median(n[ep]),other_median_umi=np.median(n[other])))
  for j,g in enumerate(genes):
   if ids[j] not in idx:continue
   r=dict(donor=i,gene=g,minimum=minimum)
   for name,mask in [('ep',ep),('other',other)]:
    r[name+'_n']=mask.sum()
    r[name+'_pct']=100*(target[j,mask]>0).mean()
    r[name+'_cpm']=target[j,mask].sum()*1e6/n[mask].sum()
   rows.append(r)
 print('complete',i,flush=True)
a=save(rows,'plexus_donors');save(qc,'plexus_qc')
out=[]
for cut in [2,3]:
 res=[]
 for gene,d in a[(a.minimum==cut)&(a.ep_n>=30)&(a.other_n>=30)].groupby('gene'):
  delta=d.ep_cpm.to_numpy()-d.other_cpm.to_numpy()
  null=np.array(list(itertools.product([-1,1],repeat=len(delta))))@delta
  p=(np.abs(null)>=abs(delta.sum())-1e-9).mean() if len(d)>=5 else np.nan
  res.append(dict(gene=gene,minimum=cut,donors=len(d),ep_pct=d.ep_pct.median(),other_pct=d.other_pct.median(),ep_cpm=d.ep_cpm.median(),other_cpm=d.other_cpm.median(),mean_diff_cpm=delta.mean(),higher=(delta>0).sum(),P=p))
 out.append(bh(pd.DataFrame(res)))
print(save(pd.concat(out),'plexus_results').round(3).to_string(index=False))
