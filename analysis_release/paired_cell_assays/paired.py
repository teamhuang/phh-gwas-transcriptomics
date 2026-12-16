"""Paired analysis of supplied tables. Does not validate acquisition or source authenticity."""
from pathlib import Path
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('folder',type=Path)
parser.add_argument('out',type=Path)
args=parser.parse_args()
args.out.mkdir(exist_ok=True,parents=True)
import pandas as pd,numpy as np,scipy.stats as st,itertools
from statsmodels.stats.multitest import multipletests
b=pd.read_excel(args.folder/'CFDP1.xlsx',sheet_name=None)
q,w,s,h,p,u=b.values()
import pandas as pd,numpy as np
def get(x,s=0):return pd.read_excel(next((args.folder/'raw_data').rglob(x+'*.xlsx')),sheet_name=s)
idx=['Donor','Group'];v=q.pivot(index=idx,columns='Readout',values='Value_reported');z=pd.DataFrame(index=v.index)
def norm(x):return x/x.xs('A',level=1).mean()
for f,k in [('Gel','Gel_contraction'),('Scratch','Migration')]:
 t=get(f).set_index(idx);z[k]=100*(1-t.iloc[:,2]/t.iloc[:,1])
t=get('WB').set_index(idx)
for g in ['CFDP1','ACTA2','TAGLN']:z['WB_'+g]=norm(t[g+'_AdjVol']/t.GAPDH_AdjVol)
t=get('IF').groupby(idx).mean(numeric_only=True)
for i,k in enumerate(['IF_ACTA2','IF_Factin']):z[k]=norm(t.iloc[:,i+1])
t=get('CCK',3);x=t[t.Group!='Blank'].groupby(idx).Raw_OD450.mean()-t[t.Group=='Blank'].Raw_OD450.mean();z['CCK8']=norm(x)*100
t=get('Quant',1);t['CT']=pd.to_numeric(t.CT,errors='coerce')
d=t.groupby(idx+['Target Name']).CT.mean().unstack()
for g in d.columns.drop('GAPDH'):
 x=d[g]-d.GAPDH;z['qPCR_'+g]=norm(2**(-x))

assert z.shape==(20,13) and z.notna().all().all() and (z-v).abs().max().max()<.005
pairs=[(1,0),(2,0),(3,1),(3,0)]
stats=[];contrasts=[]
for k in v:
 a=z[k].unstack().loc[:,list('ABCD')].values
 assert a.shape==(5,4)
 qp=k.startswith('qPCR')
 y=np.log2(a) if qp else a
 r=y-y.mean(0)-y.mean(1)[:,None]+y.mean()
 F=5*((y.mean(0)-y.mean())**2).sum()/3/(r**2).sum()*12
 J=np.eye(4)-.25;V=J@np.cov(y.T)@J
 eps=np.clip(np.trace(V)**2/(3*(V*V).sum()),1/3,1)
 ps=multipletests([st.ttest_rel(y[:,i],y[:,j]).pvalue for i,j in pairs],method='holm')[1]
 stats.append([k,*a.mean(0),F,eps,st.f.sf(F,3*eps,12*eps),*ps])
 for m,(i,j) in enumerate(pairs):
  diff=y[:,i]-y[:,j];mu=diff.mean();half=st.t.ppf(.975,4)*st.sem(diff)
  ex=np.mean(abs(np.array(list(itertools.product([-1,1],repeat=5)))@diff/5)>=abs(mu)-1e-9)
  vals=np.array([mu,mu-half,mu+half])
  contrasts.append([k,'ABCD'[i]+'-'+'ABCD'[j],'ratio' if qp else 'difference',*(2**vals if qp else vals),st.ttest_rel(y[:,i],y[:,j]).pvalue,ps[m],ex])
pd.DataFrame(stats,columns='endpoint A B C D F epsilon GG_P BA CA DB DA'.split()).to_csv(args.out/'summary.csv',index=False)
pd.DataFrame(contrasts,columns='endpoint contrast scale estimate lower upper raw_P Holm4_P exact_P'.split()).to_csv(args.out/'contrasts.csv',index=False)
z.to_csv(args.out/'reconstructed.csv')

