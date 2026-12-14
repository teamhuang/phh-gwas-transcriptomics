"""Prepare common non-palindromic SNPs within 250 kb of the SAH index SNP.
Run from the directory containing analysis/ and inputs/. DATA_DIR holds source files.
"""
import numpy as np,pandas as pd,os
from pathlib import Path
p=Path(os.getenv("DATA_DIR","../../results/01_data"))
genes=['CFDP1','RP11-252K23.2','BCAR1']
lead=75482384
gw=pd.read_csv(p/'crossdz_I9_SAH_chr16.tsv',sep='\t')
gw=gw[(gw.pos-lead).abs()<=250000].drop_duplicates('snp',keep=False)
assert gw.query("snp=='rs2738814'").pos.item()==lead
gw=gw[gw.af_alt.between(.05,.95)&(gw.ref+gw.alt).isin(['AC','AG','CA','CT','GA','GT','TC','TG'])]
eq=pd.read_csv(p/'eqtlcat_brain/eqtlgen_full_targets.tsv',sep='\t')
eq=eq[eq.sym.isin(genes)].rename(columns={'SNP':'snp'})
q=eq.merge(gw,on='snp')
q=q[((q.A1==q.alt)&(q.A2==q.ref))|((q.A1==q.ref)&(q.A2==q.alt))]
q['zq']=np.where(q.A1==q.alt,1,-1)*q.b/q.SE
q['fq']=np.where(q.A1==q.alt,q.Freq,1-q.Freq)
q['zg']=q.beta/q.sebeta
q=q[q.fq.between(.05,.95)&(q.fq-q.af_alt).abs().le(.1)]
prefix=p/'g1000_eur/g1000_eur'
bim=Path('inputs/chr16.tsv')
if not bim.exists():
 with open(prefix.with_suffix('.bim'),'rb') as h,open(bim,'wb') as w:
  for i,line in enumerate(h):
   if line.startswith(b'16\t'):w.write(str(i).encode()+b'\t'+line)
   if line.startswith(b'17\t'):break
b=pd.read_csv(bim,sep='\t',names=['j','chr','snp','cm','bp','a1','a2']).drop_duplicates('snp',keep=False)
q=q.merge(b,on='snp')
q=q[((q.a1==q.alt)&(q.a2==q.ref))|((q.a1==q.ref)&(q.a2==q.alt))]
assert (q.BP==q.bp).all()
ids=q.groupby('snp').sym.nunique()
v=q[q.snp.isin(ids[ids==3].index)].drop_duplicates('snp').sort_values('pos').copy()
with open(prefix.with_suffix('.bed'),'rb') as f:
 assert f.read(3)==bytes([108,27,1])
 G=[]
 for j in v.j:
  f.seek(3+126*j)
  G.append(np.array([2,np.nan,1,0])[(np.frombuffer(f.read(126),dtype=np.uint8)[:,None]>>np.array([0,2,4,6])&3).ravel()[:503]])
G=np.array(G)
assert np.isfinite(G).all()
G=np.where((v.a1==v.alt).values[:,None],G,2-G)
v['fr']=G.mean(axis=1)/2
ok=v.fr.between(.05,.95)&(v.fr-v.fq).abs().le(.10)&(v.fr-v.af_alt).abs().le(.10)
v=v[ok].copy();G=G[ok]
for g in genes:v[g]=q[q.sym==g].set_index('snp').loc[v.snp,'zq'].values
v[['snp','pos','ref','alt','fr','af_alt','fq','zg']+genes].to_csv('inputs/region.csv',index=False)
np.save('inputs/alt',G)
print(len(v),v.loc[v.snp=='rs2738814',['fr','af_alt','fq','zg']+genes])
# Choose tags using only position and reference LD. Always keep index SNP first.
r2=np.corrcoef(G)**2
for kb in [100,250]:
 keep=[]
 for i in np.argsort(abs(v.pos.values-lead)):
  if abs(v.pos.values[i]-lead)<=kb*1000 and (not keep or r2[i,keep].max()<.98):keep.append(i)
 x=v.iloc[keep]
 x[['snp','pos','zg']+genes].to_csv('inputs/tag%d.csv'%kb,index=False)
 np.savetxt('inputs/R%d.txt'%kb,np.corrcoef(G[keep]),fmt='%.12g')
 print(kb,len(x))
