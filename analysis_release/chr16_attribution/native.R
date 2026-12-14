# Compare catalogue SuSiE components with native FinnGen R12 SAH SuSiE log Bayes factors.
suppressPackageStartupMessages({library(coloc);library(data.table)})
g=fread('inputs/native.csv')
stopifnot(!anyDuplicated(g$rsid),sum(g$cs==1,na.rm=TRUE)==94)
y=setNames(g$lbf_variable1,g$rsid)
stopifnot(names(which.max(y))=='chr16_75482384_C_A')
mass=function(x,keys){w=exp(x-max(x));sum(w[names(w)%in%keys])/sum(w)}
out=list()
for(id in c(131,136,141,171)){
 tissue=c('Aorta','Coronary','Tibial','Cortex')[match(id,c(131,136,141,171))]
 cs=fread(sprintf('inputs/QTD000%d.cs.csv',id))
 l=fread(sprintf('inputs/QTD000%d.lbf.csv',id))
 for(k in unique(cs$cs_id)){
  z=cs[cs_id==k]
  d=l[molecular_trait_id==z$molecular_trait_id[1]]
  x=setNames(d[[paste0('lbf_variable',sub('.*_L','',k))]],d$variant)
  stopifnot(!anyDuplicated(names(x)),all(z$variant%in%names(x)),names(which.max(x))%in%z$variant)
  matched=intersect(names(x),names(y));mx=mass(x,matched);my=mass(y,matched)
  for(pr in c(1e-5,1e-6)){
   h=coloc.bf_bf(x[matched],y[matched],p1=1e-4,p2=1e-4,p12=pr,trim_by_posterior=FALSE)
   out[[length(out)+1]]=data.frame(tissue,gene=d$gene_symbol[1],cs=k,nCS=nrow(z),mx,my,eligible=mx>=.95 && my>=.95,p12=pr,h$summary)
  }
 }
}
r=rbindlist(out)
print(r[p12==1e-5,.(tissue,gene,nCS,mx,my,eligible,PP.H4.abf)])
fwrite(r,'analysis/native_coloc.csv')
