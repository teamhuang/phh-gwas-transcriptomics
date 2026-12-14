"""External bulk tissue comparisons of the two atlas findings. Run without outcome-based probe selection."""
import csv,gzip,itertools,io,os,subprocess
import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import false_discovery_control
base=Path('inputs')
# Exact symbol matches in the GEO GPL570 annotation file, verified before testing.
lookup={'203166_at':'CFDP1','210701_at':'CFDP1','236588_at':'CFDP1','223116_at':'BCAR1','232442_at':'BCAR1'}
rows=[];probes=[]
for geo in ['GSE75436','GSE26969']:
 path=base/(geo+'.gz')
 if not path.exists():
  u='https://ftp.ncbi.nlm.nih.gov/geo/series/'+geo[:-3]+'nnn/'+geo+'/matrix/'+geo+'_series_matrix.txt.gz'
  subprocess.run(['curl','-fsSL','--retry','3',u,'-o',str(path)],check=True)
 with gzip.open(path,'rt',errors='replace') as f:
  for line in f:
   if line.startswith('!Sample_title'):title=next(csv.reader([line],delimiter='\t'))[1:]
   if line.startswith('!Sample_characteristics_ch1') and 'individual:' in line:ids=np.array([int(i.split(': ')[1]) for i in next(csv.reader([line],delimiter='\t'))[1:]])
   if line.startswith('!series_matrix_table_begin'):break
  mat=pd.read_csv(io.StringIO(''.join(l for l in f if not l.startswith('!'))),sep='\t',index_col=0)
 x=mat.loc[list(lookup)].astype(float)
 print(geo,len(title),np.nanpercentile(mat.values,[1,50,99]),x.isna().sum().sum())
 assert np.isfinite(x.values).all()
 paired=geo=='GSE75436'
 if paired:
  case=np.array(['matched' not in t for t in title])
  a=np.nonzero(case)[0];b=np.nonzero(~case)[0]
  a=a[np.argsort(ids[a])];b=b[np.argsort(ids[b])]
  assert np.array_equal(ids[a],np.arange(1,16)) and np.array_equal(ids[a],ids[b])
  null=np.array(list(itertools.product([-1,1],repeat=15)))/15
 else:
  a=np.array([j for j,t in enumerate(title) if t.startswith('aneurysmal')])
  b=np.array([j for j,t in enumerate(title) if t.startswith('normal')])
  assert len(a)==len(b)==3
  null=np.array([[1/3 if j in k else -1/3 for j in range(6)] for k in itertools.combinations(range(6),3)])
 for gene in ['CFDP1','BCAR1']:
  u=x.loc[[k for k in lookup if lookup[k]==gene]]
  y=u.mean(axis=0).values
  delta=y[a].mean()-y[b].mean()
  perm=null@(y[a]-y[b] if paired else y)
  p=np.mean(np.abs(perm)>=abs(delta)-1e-10)
  rows.append(dict(dataset=geo,gene=gene,paired=paired,n_per_group=len(a),n_probes=len(u),mean_difference=delta,p=p,permutations=len(perm)))
  for probe,h in u.iterrows():probes.append(dict(dataset=geo,gene=gene,probe=probe,difference=h.values[a].mean()-h.values[b].mean()))
r=pd.DataFrame(rows);r['q']=false_discovery_control(r.p)
print(r.to_string(index=False));print(pd.DataFrame(probes))
r.to_csv('analysis/bulk.csv',index=False);pd.DataFrame(probes).to_csv('analysis/probes.csv',index=False)
