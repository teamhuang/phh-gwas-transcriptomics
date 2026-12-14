import pandas as pd,numpy as np,gzip
e=pd.read_csv('inputs/aligned.csv')
z=e[e.gene.isin(['CFDP1','BCAR1','RP11-252K23.2'])]
k=set(z.loc[(z.pos-75482384).abs()<=250000,'key'])
k.update(z.loc[z.p<5e-8,'key'])
k.update(pd.read_csv('inputs/picks.csv').key)
s=pd.read_csv('inputs/SUSIE.snp.gz',sep='\t',usecols=['region','v','position','rsid','prob','cs','cs_99','alpha1','lbf_variable1'])
s=s[s.region.str.startswith('chr16:')].copy()
s.to_csv('inputs/native.csv',index=False)
f=pd.read_csv('inputs/FINEMAP.snp.gz',sep='\t',usecols=['v','prob','region'])
v=s[s.cs==1].merge(f[['v','prob']],on='v',how='left',suffixes=['','_fm']).sort_values('prob',ascending=False)
assert len(v)==94
k.update(v.rsid)
q={}
with gzip.open('inputs/ldregion.gz','rb') as h:
 kb={i.encode() for i in k}
 for l in h:
  a=l.split(b'\t')
  if a[2] in kb and a[3] in kb:q[(a[2].decode(),a[3].decode())]=float(a[4])
m=pd.DataFrame([(x,y,r) for (x,y),r in q.items()],columns=['a','b','r'])
m.to_csv('inputs/ld.csv',index=False)
assert max(abs(r-q[y,x]) for (x,y),r in q.items())<1e-6
lead='chr16_75482384_C_A'
v['r2_index']=v.rsid.map(lambda i:q.get((lead,i),1 if i==lead else np.nan)**2)
v=v.rename(columns={'rsid':'key','prob':'susie_pip','prob_fm':'finemap_pip'})
import os
gw=pd.read_csv(os.path.join(os.getenv('DATA_DIR','../../results/01_data'),'crossdz_I9_SAH_chr16.tsv'),sep='\t')
gw['key']='chr16_'+gw.pos.astype(str)+'_'+gw.ref+'_'+gw.alt
v=v.merge(gw[['snp','key']].drop_duplicates('key'),how='left',on='key')
print(v[['key','snp','susie_pip','finemap_pip','r2_index']].head())
print(v.r2_index.min(),v.r2_index.isna().sum(),v.finemap_pip.max(),len(q),len(k))
v[['key','snp','susie_pip','finemap_pip','r2_index']].to_csv('analysis/native_set.csv',index=False)
