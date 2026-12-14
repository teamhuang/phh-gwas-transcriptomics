"""Use only rounded results displayed on public variant pages of China Kadoorie Biobank PheWeb.
Walters et al. Cell Genomics 2023. CC BY 4.0. Derived estimates reflect harmonization and rounding.
No whole-study archive, private keys or participant data are used.
"""
import pandas as pd,numpy as np,requests,re,json,time
from scipy.stats import norm
from pathlib import Path
fixed=pd.read_csv('analysis/fixed.csv')
records=[]
for x in fixed.itertuples():
 k=f'16-{x.pos}-{x.ref}-{x.alt}'
 f=Path('inputs')/(k+'.html')
 if not f.exists():
  r=requests.get('https://pheweb.ckbiobank.org/variant/'+k,timeout=35)
  if r.status_code not in [200,404]:r.raise_for_status()
  f.write_bytes(r.content);time.sleep(.8)
 m=re.search(r'window.variant = (.*);',f.read_text(encoding='utf-8'))
 if not m:
  print(x.snp,'no page',flush=True);continue
 z=json.loads(m[1])
 assert str(z['chrom'])=='16' and int(z['pos'])==x.pos and x.ref==z['ref'] and x.alt==z['alt']
 assert not z.get('rsids') or x.snp in z['rsids']
 row=[j for j in z['phenos'] if j['phenocode']=='i60']
 if len(row)!=1 or not {'beta','sebeta'}<=row[0].keys():print(x.snp,'no I60 effect');continue
 j=row[0]
 assert j['num_cases']==602 and j['num_controls']==75712 and j['sebeta']>0
 records.append(dict(gene=x.gene,snp=x.snp,bx=x.bx_alt,by=j['beta'],se=j['sebeta'],af=j.get('af'),reported_p=j['pval']))
a=pd.DataFrame(records);a.to_csv('inputs/ckb_aligned.csv',index=False);print(a)
res=[]
for gene,t in a.groupby('gene'):
 x=t.bx.to_numpy();y=t.by.to_numpy();w=t.se.to_numpy()**-2
 b=(w*x)@y/((w*x)@x);Q=w@(y-x*b)**2
 se=np.sqrt(max(1,Q/max(1,len(x)-1))/((w*x)@x))
 res.append(dict(gene=gene,available=len(x),fixed=sum(fixed.gene==gene),matches=' '.join(t.snp),ratio=b,se=se,OR=np.exp(b),lo=np.exp(b-1.96*se),hi=np.exp(b+1.96*se),p=2*norm.sf(abs(b/se)),Q=Q))
print(pd.DataFrame(res).to_string(index=False))
pd.DataFrame(res).to_csv('analysis/ckb_summary.csv',index=False)
