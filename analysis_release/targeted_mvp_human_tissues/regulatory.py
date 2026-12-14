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
variants='rs1017239 rs144287946 rs66685023 rs7206731 rs11149831 rs2738814 rs4820308 rs111501686 rs1129448 rs186669991 rs75464485'.split()
alleles='CT AG CT GA GA CA GA CT GA GT GA'.split()
# GRCh38 REF and ALT as indexed by GTEx. Sign is per alternate allele.
tissues=['Aorta','Coronary','Tibial']
gtids=['CFDP1','ENSG00000261783','BCAR1','GCAT','TRIOBP']
def read(k):return json.loads((raw/k).read_bytes())
loops=[]
for cell in ['EC','SMC']:
 with gzip.open(raw/(cell+'.bed.gz'),'rt') as f:
  for l in f:
   r=l.split()
   if r[0] not in ['chr16','chr22'] or r[0]!=r[3] or float(r[8])>.01:continue
   for start,end,start2,end2 in [(1,2,4,5),(4,5,1,2)]:loops.append((cell,r[0],int(r[start]),int(r[end]),int(r[start2]),int(r[end2]),float(r[8])))
out=[];matches=[]
for v,al in zip(variants,alleles):
 m=next(x for x in read(v)['mappings'] if x['seq_region_name'] in ('16','22'))
 chrom='chr'+m['seq_region_name'];pos=m['start']
 assert set(al)<=set(m['allele_string'].split('/'))
 cc=read('ccre_'+v)['encodeCcreCombined']
 for name,key in zip(genes,gtids):
  info=read(key)['data'][0]
  if info['chromosome']!=chrom:continue
  tss=info['start'] if info['strand']=='+' else info['end']
  q=dict(variant=v,chrom=chrom,pos=pos,ref=al[0],alt=al[1],gene=name,tss=tss,ccre='|'.join(a['name']+' '+a['ccre'] for a in cc))
  for t in tissues:
   info2=read(key+'_Artery_'+t)
   assert info2['paging_info']['totalNumberOfItems']==len(info2['data'])
   z=[a for a in info2['data'] if a['snpId']==v]
   assert len(z)<=1
   if z:assert z[0]['variantId']==f'{chrom}_{pos}_{al[0]}_{al[1]}_b38',z
   q[t+'_NES']=z[0]['nes'] if z else np.nan;q[t+'_P']=z[0]['pValue'] if z else np.nan
  for cell in ['EC','SMC']:
   hits=[x for x in loops if x[0]==cell and x[1]==chrom and x[2]<=pos-1<x[3] and x[4]<tss+2000 and x[5]>tss-2001]
   q[cell]=len(hits)
   for hit in hits:matches.append(dict(variant=v,gene=name,cell=cell,chrom=chrom,start=hit[2],end=hit[3],other_start=hit[4],other_end=hit[5],q=hit[6]))
  out.append(q)
t=save(out,'regulatory')
if matches:save(matches,'loop_hits')
print(t.loc[(t.EC+t.SMC>0)|t.Coronary_NES.notna(),['variant','gene','Aorta_NES','Coronary_NES','Tibial_NES','EC','SMC']].to_string(index=False))
print(len(out),len(matches))
