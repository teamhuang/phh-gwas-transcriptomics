suppressPackageStartupMessages({library(susieR);library(coloc)})
set.seed(42)
metrics=sets=signal=list()
for (kb in c(100,250)) {
 v=read.csv(sprintf("inputs/tag%d.csv",kb),check.names=FALSE)
 R=as.matrix(read.table(sprintf("inputs/R%d.txt",kb)))
 dimnames(R)=list(v$snp,v$snp)
 stopifnot(max(abs(R-t(R)))<1e-8,nrow(R)==nrow(v))
 R=(R+t(R))/2+diag(1e-6,nrow(R))
 fits=list()
 for(t in names(v)[3:6]){
  z=setNames(v[[t]],v$snp); n=if(t=="zg")454456 else 31684
  s=estimate_s_rss(z,R,n=n)
  a=susie_rss(z=z,R=R,n=n,L=5,estimate_residual_variance=FALSE,estimate_prior_method="EM",coverage=.95,min_abs_corr=.5,max_iter=1000,tol=1e-4)
  fits[[t]]=a
  print(c(kb,t,round(s,5),a$converged,length(a$sets$cs)))
  metrics[[length(metrics)+1]]=data.frame(kb,trait=t,n_snp=nrow(R),s,converged=a$converged,n_sets=length(a$sets$cs),max_pip=max(a$pip),top=v$snp[which.max(a$pip)])
  for(cs in names(a$sets$cs)){
   j=a$sets$cs[[cs]]
   sets[[length(sets)+1]]=data.frame(kb,trait=t,cs,snp=v$snp[j],position=v$pos[j],pip=a$pip[j],min_abs_r=min(abs(R[j,j])))
  }
 }
 for(t in names(v)[4:6]){
  a=fits[[t]];b=fits[['zg']]
  if(!a$converged || !b$converged || !length(a$sets$cs) || !length(b$sets$cs))next
  h=coloc.susie(a,b,p1=1e-4,p2=1e-4,p12=1e-5,trim_by_posterior=FALSE)
  signal[[length(signal)+1]]=data.frame(kb,gene=t,h$summary,check.names=FALSE)
 }
}
metrics0=do.call(rbind,metrics)
for(i in seq_along(signal)){
 x=signal[[i]]
 dd=subset(metrics0,kb==x$kb[1] & trait%in%c('zg',x$gene[1]))
 signal[[i]]$eligible=all(dd$converged & dd$s<=.05)
}
for(k in c('metrics','sets','signal'))write.csv(do.call(rbind,get(k)),paste0('analysis/',k,'.csv'),row.names=FALSE)
