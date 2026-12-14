import pandas as pd,numpy as np

from scipy.stats import chi2,norm,false_discovery_control
genes=['CFDP1','BCAR1','RP11-252K23.2']
Z=np.load('inputs/Z.npy')
e=pd.read_csv('inputs/aligned.csv')
def simple(a):
 x=a.bx.values;y=a.beta.values;w=a.sebeta.values**-2
 t=(w*x)@y/((w*x)@x)
 q=w@(y-x*t)**2;se=np.sqrt(max(1,q/max(1,len(a)-1))/((w*x)@x))
 return dict(k=len(a),estimate=t,se=se,OR=np.exp(t),low=np.exp(t-1.96*se),high=np.exp(t+1.96*se),p=2*norm.sf(abs(t/se)),Q=q,max_weight=(w*x*x).max()/sum(w*x*x))
probes=pd.read_csv('analysis/probes.csv')
for fn in ['picks','tied']:
 v=pd.read_csv('inputs/'+fn+'.csv')
 r=pd.DataFrame([dict(gene=g,**simple(a)) for g,a in v.groupby('gene')])
 r['BH']=false_discovery_control(r.p);r['Bonf']=np.minimum(1,len(r)*r.p);r['BH18']=np.minimum(1,r.BH*len(probes)/len(r))
 r=probes.merge(r,on='gene',how='left')
 r['n_aligned']=r.gene.map(e.groupby('gene').size());r['max_F']=r.gene.map(e.groupby('gene').F.max())
 r.to_csv('analysis/region_'+fn+'.csv',index=False)
 print(fn,r.loc[(r.BH<.05)|r.gene.isin(genes),['gene','k','OR','p','BH','Bonf']].to_string(index=False))
 if fn=='picks':v.drop(columns=['idx','key']).to_csv('analysis/instruments.csv',index=False)
# Summary conditional Q under separable LD and exposure estimation error correlations.
# y_j = X_-j delta. Use no-intercept OLS slopes to evaluate Q with covariance sum_ab c_a c_b rho_ab D_a R D_b.
def qcond(X,S,R,j,rho):
 C=np.full((3,3),rho);np.fill_diagonal(C,1.)
 others=[i for i in range(3) if i!=j]
 def objective(delta):
  c=np.zeros(3);c[j]=1;c[others]=-delta
  r=X@c;D=S*c
  return r@np.linalg.solve(R*(D@C@D.T),r)
 init=np.linalg.lstsq(X[:,others],X[:,j],rcond=None)[0]
 return objective(init)/(len(X)-2)
def matrix(k,ld):
 A=ld[ld.a.isin(k)&ld.b.isin(k)].pivot(index='a',columns='b',values='r').reindex(index=k,columns=k).fillna(0).to_numpy()
 np.fill_diagonal(A,1)
 return A
if __name__=='__main__':
 ld=pd.read_csv('inputs/ld.csv')
 res=[]
 for r2 in [.001,.01,.05,.1,.2]:
  v=pd.read_csv('inputs/joint'+str(r2)+'.csv')
  if len(v)<=3:continue
  X,S=[e[e.gene.isin(genes)].pivot(index='idx',columns='gene',values=z).loc[v.idx,genes].to_numpy() for z in ['bx','SE']]
  y=v.beta.to_numpy();sy=v.sebeta.to_numpy();R=Z[v.idx]@Z[v.idx].T
  # PLINK --r-unphased default counts the major allele, not necessarily ALT.
  sign=np.sign(v.af_alt.to_numpy()-.5)
  A=matrix(v.key,ld)*np.outer(sign,sign)
  if r2==.01:
   ids=np.triu_indices(len(A),1)
   pd.DataFrame(dict(snp1=v.snp.values[ids[0]],snp2=v.snp.values[ids[1]],EUR=R[ids],FIN_sparse=A[ids])).to_csv('analysis/ld_check.csv',index=False)
   pd.DataFrame(dict(snp=v.snp,ref=v.ref,alt=v.alt,by1=y,sy=sy,**{g:X[:,i] for i,g in enumerate(genes)},**{g+'_se':S[:,i] for i,g in enumerate(genes)})).to_csv('analysis/joint.csv',index=False)
  assert set(v.key)<=set(ld.a)
  for ref,L in [('EUR',R),('Finnish_sparse',A)]:
   if np.linalg.eigvalsh(L).min()<=0:continue
   W=np.linalg.inv(L*np.outer(sy,sy))
   cov=np.linalg.inv(X.T@W@X);t=cov@X.T@W@y
   resid=y-X@t;q=resid@W@resid
   se=np.sqrt(np.diag(cov)*max(1,q/(len(y)-3)))
   for j,g in enumerate(genes):
    ff=[qcond(X,S,R,j,rho) for rho in [-.3,0,.3,.6]]
    res.append(dict(gene=g,r2=r2,reference=ref,k=len(y),Q=q,Qp=chi2.sf(q,len(y)-3),F_diagonal=qcond(X,S,np.eye(len(X)),j,0),conditional_F=ff[1],F_min=min(ff),F_max=max(ff),beta=t[j],se=se[j],OR=np.exp(t[j]),low=np.exp(t[j]-1.96*se[j]),high=np.exp(t[j]+1.96*se[j]),p=2*norm.sf(abs(t[j]/se[j]))))
 r=pd.DataFrame(res)
 r.to_csv('analysis/mvmr.csv',index=False)
 print(r[r.r2==.01][['gene','reference','conditional_F','F_min','F_max','OR','low','high','p','Qp']].round(4).to_string(index=False))
