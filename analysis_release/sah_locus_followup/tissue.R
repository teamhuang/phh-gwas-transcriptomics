suppressPackageStartupMessages({library(data.table);library(coloc);library(susieR)})
set.seed(42)
src=Sys.getenv('DATA_DIR','../../results/01_data')
gw=fread(file.path(src,'crossdz_I9_SAH_chr16.tsv'))
gw=gw[abs(pos-75482384)<=500000 & af_alt>=.01 & af_alt<=.99 & nchar(ref)==1 & nchar(alt)==1]
gw=gw[!duplicated(snp)&!duplicated(snp,fromLast=TRUE)]
setnames(gw,c('beta','pval','snp','pos'),c('by1','py','rsid','position'))
rows=post=signals=list()
tag=fread('inputs/tag250.csv');R=as.matrix(fread('inputs/R250.txt',header=FALSE))
dimnames(R)=list(tag$snp,tag$snp)
R=(R+t(R))/2+diag(1e-6,nrow(R))
fit=function(z,n,R)susie_rss(z=z,R=R,n=n,L=5,estimate_residual_variance=FALSE,estimate_prior_method='EM',coverage=.95,min_abs_corr=.5,max_iter=1000,tol=1e-4)
for(id in c(131,136,141,171)){
 f=sprintf("QTD000%d.csv",id)
 e=fread(if(id==171 && !file.exists(file.path('inputs',f)))file.path(src,'eqtlcat_brain',f) else file.path('inputs',f))
 tissue=c('Aorta','Coronary','Tibial','Cortex')[match(id,c(131,136,141,171))]
 for(g in c('CFDP1','RP11-252K23.2','BCAR1')){
  x=e[gene_symbol==g & maf>=.01 & se>0 & type=='SNP']
  x=x[!duplicated(rsid)&!duplicated(rsid,fromLast=TRUE)]
  m=merge(x,gw,by=c('rsid','position','ref','alt'))
  m=m[abs(ac/an-af_alt)<=.1]
  n=max(m$an)/2
  stopifnot(nrow(m)>1000,n==c(472,268,689,268)[match(id,c(131,136,141,171))])
  dx=list(beta=m$beta,varbeta=m$se^2,snp=m$rsid,MAF=m$maf,type='quant',N=n)
  dy=list(beta=m$by1,varbeta=m$sebeta^2,snp=m$rsid,type='cc',N=454456,s=4180/454456)
  for(pr in c(1e-5,1e-6)){
   invisible(capture.output(ab<-coloc.abf(dx,dy,p1=1e-4,p2=1e-4,p12=pr)))
   post[[length(post)+1]]=data.frame(tissue,gene=g,p12=pr,t(ab$summary),top=ab$results$snp[which.max(ab$results$SNP.PP.H4)])
  }
  # Test the externally selected SAH index in each tissue. Lead eQTL chosen solely by expression P.
  h=m[rsid=='rs2738814'];stopifnot(nrow(h)==1,h$alt=='A')
  u=m[order(pvalue,rsid)][1]
  k=which(tag$snp %in% m$rsid)
  z=m[match(tag$snp[k],rsid),beta/se];names(z)=tag$snp[k]
  zz=setNames(tag$zg[k],tag$snp[k]);r=R[k,k]
  a=fit(z,n,r);b=fit(zz,454456,r)
  sx=estimate_s_rss(z,r,n=n);sy=estimate_s_rss(zz,r,n=454456)
  eligible=a$converged && b$converged && sx<=.05 && sy<=.05 && length(a$sets$cs)>0 && length(b$sets$cs)>0
  if(a$converged && b$converged && length(a$sets$cs)>0 && length(b$sets$cs)>0){
   cs=coloc.susie(a,b,p1=1e-4,p2=1e-4,p12=1e-5,trim_by_posterior=FALSE)
   signals[[length(signals)+1]]=data.frame(tissue,gene=g,eligible,cs$summary)
  }
  rows[[length(rows)+1]]=data.frame(tissue,gene=g,n,index_beta=h$beta,index_se=h$se,index_p=h$pvalue,lead=u$rsid,lead_alt=u$alt,lead_p=u$pvalue,lead_beta=u$beta,lead_se=u$se,by1=u$by1,sy1=u$sebeta,p_sah=u$py,n_tags=length(k),sx,sy,csx=length(a$sets$cs),csy=length(b$sets$cs),convx=a$converged,convy=b$converged,eligible)
 }
}
r=rbindlist(rows);r[,index_q:=p.adjust(index_p,'BH')]
r[,strong:=lead_p<5e-8]
r[strong==TRUE,c('OR','low','high'):=list(exp(by1/lead_beta),exp(by1/lead_beta-1.96*sy1/abs(lead_beta)),exp(by1/lead_beta+1.96*sy1/abs(lead_beta)))]
r[strong==TRUE,q_sah:=p.adjust(p_sah,'BH',n=12)]
fwrite(r,'analysis/tissue.csv')
fwrite(rbindlist(post),'analysis/abf.csv')
fwrite(rbindlist(signals),'analysis/tissue_signals.csv')
print(r[,.(tissue,gene,n_tags,sx,sy,csx,csy,eligible)])
