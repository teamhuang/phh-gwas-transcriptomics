"""Prepare common alleles, reference genotypes and regional instruments. Run extract.py first."""
import pandas as pd,numpy as np,os
from pathlib import Path
base=Path(os.getenv('DATA_DIR','../../results/01_data'))
g=pd.read_csv(base/'crossdz_I9_SAH_chr16.tsv',sep='\t').drop_duplicates('snp',keep=False)
g=g[(g.pos-75482384).abs().le(1e6)&g.af_alt.between(.01,.99)&(g.ref+g.alt).isin(['AC','AG','CA','CT','GA','GT','TC','TG'])]
e=pd.read_csv('inputs/region.tsv',sep='\t').rename(columns={'SNP':'snp'})
names=pd.read_csv(base/'eQTLGen_probe_symbol_map.csv').drop_duplicates('probeID').set_index('probeID').gene_symbol
e['gene']=e.Probe.map(names).fillna(e.Probe).replace({'ENSG00000166848':'TERF2IP'})
e[['Probe','gene','Probe_bp']].drop_duplicates().to_csv('analysis/probes.csv',index=False)
prefix=base/'g1000_eur/g1000_eur'
bim=Path('inputs/chr16.tsv')
if not bim.exists():
 with open(prefix.with_suffix('.bim'),'rb') as h,open(bim,'wb') as w:
  for i,line in enumerate(h):
   if line.startswith(b'16\t'):w.write(str(i).encode()+b'\t'+line)
   if line.startswith(b'17\t'):break
b=pd.read_csv(bim,sep='\t',names=['j','chr','snp','cm','bp','a1','a2']).drop_duplicates('snp',keep=False)
g=g.merge(b,on='snp')
g=g[((g.a1==g.alt)&(g.a2==g.ref))|((g.a1==g.ref)&(g.a2==g.alt))].sort_values('j')
g=g[g.snp.isin(e.snp)]
with open(prefix.with_suffix('.bed'),'rb') as f:
 assert f.read(3)==bytes([108,27,1])
 A=[]
 for j in g.j:
  f.seek(3+126*j)
  A.append(np.frombuffer(f.read(126),dtype=np.uint8))
G=np.array([2,np.nan,1,0])[(np.array(A)[:,:,None]>>np.array([0,2,4,6])&3).reshape(len(g),-1)[:,:503]]
assert np.isfinite(G).all()
G=np.where((g.a1==g.alt).values[:,None],G,2-G)
g['fr']=G.mean(axis=1)/2
g['idx']=np.arange(len(g))
g['key']='chr16_'+g.pos.astype(str)+'_'+g.ref+'_'+g.alt
g=g[g.fr.between(.01,.99)&(g.fr-g.af_alt).abs().le(.10)]
e=e.merge(g,on='snp')
e=e[((e.A1==e.alt)&(e.A2==e.ref))|((e.A1==e.ref)&(e.A2==e.alt))]
e['bx']=np.where(e.A1==e.alt,e.b,-e.b)
e['fe']=np.where(e.A1==e.alt,e.Freq,1-e.Freq)
e=e[e.fe.between(.01,.99)&(e.fe-e.fr).abs().le(.10)&(e.fe-e.af_alt).abs().le(.1)&(e.bp==e.BP)&(e.SE>0)&(e.sebeta>0)].drop_duplicates(['gene','snp'],keep=False)
e['F']=(e.bx/e.SE)**2
e=e[['gene','snp','idx','pos','ref','alt','key','fr','fe','af_alt','bx','SE','p','F','beta','sebeta','pval']]
e.to_csv('inputs/aligned.csv',index=False)
Z=(G-G.mean(axis=1)[:,None])/G.std(axis=1)[:,None]/np.sqrt(503)
np.save('inputs/Z.npy',Z)
def clump(a,r2):
 k=[]
 for j in a.idx:
  if not k or max((Z[k]@Z[j])**2)<r2:k.append(j)
 return a[a.idx.isin(k)]
iv=e[(e.p<5e-8)&(e.F>10)].sort_values(['p','snp'])
pd.concat([clump(a,.001) for _,a in iv.groupby('gene')]).to_csv('inputs/tied.csv',index=False)
iv=iv.sort_values(['F','snp'],ascending=[False,True])
picks=pd.concat([clump(a,.001) for _,a in iv.groupby('gene')])
picks.to_csv('inputs/picks.csv',index=False)
print(picks.groupby('gene').size())
genes=['CFDP1','BCAR1','RP11-252K23.2']
shared=e[e.gene.isin(genes)].groupby('idx').size()
u=iv[iv.gene.isin(genes)&iv.idx.isin(shared[shared==3].index)].drop_duplicates('idx')
for r2 in [.001,.01,.05,.1,.2]:
 x=clump(u,r2);print(r2,len(x),x.snp.values[:9])
 x.to_csv('inputs/joint'+str(r2)+'.csv',index=False)
