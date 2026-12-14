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
a=pd.read_csv(raw/'screen.csv').dropna(subset=['raw_fdr']).merge(pd.read_csv(raw/'selection.csv'),on='gene',validate='many_to_one')
m={'I9_SAH':'sah','I9_ICH':'ich','G6_HYDROCEPH':'hydrocephalus','G6_HCCOMM':'communicating_hc','G6_HCOBSTR':'obstructive_hc'}
assert len(a)==810
saved=[]
for label,t in [('original',a),('remove_matched',a[a.reverse_endpoint.map(m)!=a.outcome_set]),('remove_all_reverse',a[a.source!='Reverse MR'])]:
 t=t.copy();t['new_q']=multipletests(t.raw_pval,method='fdr_bh')[1]
 if label=='original':assert np.allclose(t.raw_fdr,t.new_q)
 t['family']=label
 print(label,len(t),len(t[t.new_q<.05]),t.nsmallest(3,'new_q')[['gene','outcome_set','new_q']].values.tolist());saved.append(t)
save(pd.concat(saved),'selection_sensitivity')
