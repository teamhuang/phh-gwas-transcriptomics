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
from scipy.optimize import brentq
iv=pd.read_csv(pub/'instrument_data.csv').set_index('SNP')
cf=iv[iv.gene=='CFDP1'];lead='rs1017239'
def estimate(xs,ys,ss):
 x=np.asarray(xs);y=np.asarray(ys);s=np.asarray(ss)
 w=(x/s)**2;b=(x*y/s**2).sum()/w.sum();Q=(((y-b*x)/s)**2).sum()
 se=math.sqrt(max(1,Q/max(1,len(x)-1))/w.sum())
 return b,se,Q,w/w.sum()
def power(r):
 return stats.norm.sf(1.95996398454-r)+stats.norm.cdf(-1.95996398454-r)
mde=brentq(lambda z:power(z)-.8,0,10)
records=[]
target=math.log(1.26)
def report(name,ids,y,se,linear=False):
 if not len(ids):return
 b,s,Q,w=estimate(iv.loc[ids,'raw_beta.exposure'],y,se)
 f=(lambda x:x) if linear else math.exp
 rate=642/361194;exp=target*rate*(1-rate) if linear else target
 records.append(dict(source=name,n=len(ids),ids='|'.join(ids),b=b,se=s,estimate=f(b),lower=f(b-1.96*s),upper=f(b+1.96*s),P=2*stats.norm.sf(abs(b/s)),Q=Q,lead_weight=w[ids.index(lead)] if lead in ids else 0,scale='linear' if linear else 'OR',power_at_1_26=power(exp/s) if name!='RP11 MVP' else None,mde80=f(mde*s),expected=exp if name!='RP11 MVP' else None))
def both(name,values,linear=False):
 for omit in (False,True):
  ids=[i for i in cf.index if i in values and not(omit and i==lead)]
  report(name+(' minus lead' if omit else ''),ids,[values[i][0] for i in ids],[values[i][1] for i in ids],linear)
both('FinnGen',{k:(r['beta.outcome'],r['se.outcome']) for k,r in cf.iterrows()})
uk=pd.read_csv(raw/'ukb_sah_results.csv')
both('UKB',{r.SNP:(r.aligned_beta,r.se) for r in uk.itertuples() if r.status=='eligible'},True)
bbj=pd.read_csv(raw/'bbj_original_matches.csv')
both('BBJ',{r.SNP:(r.beta_y_al,r.se_y) for r in bbj.itertuples()})
if (raw/'mvp_hits.tsv').exists():
 m=pd.read_csv(raw/'mvp_hits.tsv',sep='\t');assert not m.SNP_ID.duplicated().any()
 vals={}
 for _,r in m.iterrows():
  k=r.SNP_ID
  if k not in iv.index:continue
  if set([r.ref,r.alt])!=set(iv.loc[k,['effect_allele.exposure','other_allele.exposure']]) or r.r2<.3:continue
  assert r.ea in (r.ref,r.alt) and r.num_cases==737 and r.num_controls==449997
  lo,hi=map(float,r.ci.split(','));s=(math.log(hi)-math.log(lo))/3.92
  b=math.log(r['or'])*(1 if r.ea==iv.loc[k,'effect_allele.exposure'] else -1)
  vals[k]=(b,s)
 both('MVP',vals)
 if 'rs11149831' in vals:
  b,s=vals['rs11149831'];report('RP11 MVP',['rs11149831'],[b],[s])
 if 'MVP' in [r['source'] for r in records]:
  z=[r for r in records if r['source'] in ['MVP','BBJ']]
  b,s,Q,w=estimate([1,1],[x['b'] for x in z],[x['se'] for x in z])
  save([dict(estimate=math.exp(b),lo=math.exp(b-1.96*s),hi=math.exp(b+1.96*s),P=2*stats.norm.sf(abs(b/s)),Q=Q,Q_P=stats.chi2.sf(Q,1))],'external_synthesis')
  print('exploratory MRE synthesis',math.exp(b),math.exp(b-1.96*s),math.exp(b+1.96*s),2*stats.norm.sf(abs(b/s)),Q,stats.chi2.sf(Q,1))
t=save(records,'targeted_estimates')
print(t[['source','n','estimate','lower','upper','P','lead_weight','power_at_1_26','mde80']].round(6).to_string(index=False))
if (raw/'mvp_hits.tsv').exists():
 audit=[]
 for k,(b,s) in vals.items():
  r=m[m.SNP_ID==k].iloc[0];assert abs(r.pos-int(json.loads((raw/k).read_bytes())['mappings'][0]['start']))==0
  af=r.af if r.ea==iv.loc[k,'effect_allele.exposure'] else 1-r.af
  a=r.case_af-r.control_af
  assert np.sign(a)==np.sign(math.log(r['or']))
  audit.append(dict(SNP=k,EA=iv.loc[k,'effect_allele.exposure'],aligned_af=af,aligned_beta=b,SE=s,r2=r.r2,raw_P=r.pval,implied_P=2*stats.norm.sf(abs(b/s))))
 save(audit,'mvp_alignment')
 more=[]
 for label,keep in [('all',list(cf.index))]+[('omit '+v,[x for x in cf.index if x!=v]) for v in cf.index]+[('common variants',[x['SNP'] for x in audit if .05<=x['aligned_af']<=.95 and x['SNP'] in cf.index]),('two original BBJ matches',[x for x in cf.index if x in set(bbj.SNP)])]:
  x=cf.loc[keep,'raw_beta.exposure'].to_numpy();y=np.array([vals[k][0] for k in keep]);s=np.array([vals[k][1] for k in keep])
  b,se,q,w=estimate(x,y,s)
  b2=np.sum(x*y/s**2)/np.sum(x**2/s**2)
  assert abs(b2-b)<1e-12
  more.append(dict(label=label,ids='|'.join(keep),OR=math.exp(b),lower=math.exp(b-1.96*se),upper=math.exp(b+1.96*se),P=2*stats.norm.sf(abs(b/se)),Q=q,Q_P=stats.chi2.sf(q,len(x)-1),max_weight=max(w),dominant=keep[int(w.argmax())]))
 print(save(more,'mvp_sensitivity')[['label','OR','lower','upper','P','Q_P','max_weight','dominant']].round(4).to_string(index=False))
 rate=642/361194
 for name in ['MVP','UKB','BBJ']:
  r=t[t.source==name].iloc[0];f=t[t.source=='FinnGen'].iloc[0]
  scale=rate*(1-rate) if name=='UKB' else 1
  print('contrast',name,2*stats.norm.sf(abs(r.b-f.b*scale)/math.hypot(r.se,f.se*scale)))
