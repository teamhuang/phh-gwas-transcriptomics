"""Sensitivity to removal of markers in Finnish LD with the reverse-screen instrument.
The selection rule targets a preselected locus and does not undo the original search."""
import numpy as np,pandas as pd,gzip,os
from scipy.stats import norm
from pathlib import Path
base=Path(os.getenv('DATA_DIR','../../results/01_data'))
lead='chr16_75482384_C_A'
fix=pd.read_csv('analysis/fixed.csv')
fix['key']='chr16_'+fix.pos.astype(str)+'_'+fix.ref+'_'+fix.alt
gw=pd.read_csv(base/'crossdz_I9_SAH_chr16.tsv',sep='\t')
a=fix.merge(gw[['snp','pos','ref','alt','beta','sebeta']],on=['snp','pos','ref','alt'])
b=pd.read_csv('inputs/picks.csv');b=b[b.gene.isin(a.gene)]
r2={};present=set();target=set(a.key)|set(b.key)
with gzip.open('inputs/ldregion.gz','rb') as f:
 keys=set(x.encode() for x in target)
 for line in f:
  w=line.split(b'\t')
  if w[2] not in keys:continue
  present.add(w[2].decode())
  if w[3]==lead.encode():r2[w[2].decode()]=float(w[5])
print('not represented',target-present)
rows=[]
for label,x in [('fixed',a.rename(columns={'bx_alt':'bx'})),('regional',b)]:
 for gene,z in x.groupby('gene'):
  for threshold in [1,.5,.1,.01]:
   t=z if threshold==1 else z[z.key.map(lambda k:k in present and r2.get(k,0)<threshold)]
   est={}
   if len(t):
    w=t.sebeta.values**-2;y=t.beta.values;v=t.bx.values
    slope=(w*v)@y/((w*v)@v);Q=w@((y-slope*v)**2)
    se=np.sqrt(max(1,Q/max(1,len(v)-1))/((w*v)@v))
    est=dict(beta=slope,se=se,OR=np.exp(slope),lo=np.exp(slope-1.96*se),hi=np.exp(slope+1.96*se),p=2*norm.sf(abs(slope/se)))
   rows.append(dict(instruments=label,gene=gene,keep_below_r2=threshold,k=len(t),included=' '.join(t.snp),**est))
r=pd.DataFrame(rows);r.to_csv('analysis/excluding_reverse_ld.csv',index=False)
print(r[(r.keep_below_r2==.10)|(r.keep_below_r2==1)][['instruments','gene','k','OR','lo','hi','p']].round(5).to_string(index=False))
pd.DataFrame([dict(key=k,present=k in present,rs2738814_r2=r2.get(k,'<0.01' if k in present else 'NA')) for k in sorted(target)]).to_csv('analysis/reverse_ld.csv',index=False)
