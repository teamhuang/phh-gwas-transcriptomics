suppressPackageStartupMessages({library(coloc);library(data.table)})
root=Sys.getenv('DATA_DIR','../../results/01_data')
gw=fread(file.path(root,'crossdz_I9_SAH_chr16.tsv'))
gw=gw[abs(pos-75482384)<=500000 & af_alt>=.01 & af_alt<=.99 & nchar(ref)==1 & nchar(alt)==1]
gw=gw[!duplicated(snp)&!duplicated(snp,fromLast=TRUE)]
setnames(gw,c('beta','pval','snp','pos'),c('by1','py','rsid','position'))
res=list()
for(i in seq_along(c(919,933,934,935))){
 id=c(919,933,934,935)[i]; n=c(73,58,72,57)[i]
 tissue=c('Arteriole','Systemic venous','Venule','Alveolar capillary type 2')[i]
 x=fread(sprintf("inputs/QTD000%d.csv",id))
 for(g in c('CFDP1','BCAR1','RP11-252K23.2')){
  a=x[gene_symbol==g & type=='SNP' & maf>=.01 & se>0]
  a=a[!duplicated(rsid)&!duplicated(rsid,fromLast=TRUE)]
  m=merge(a,gw,by=c('rsid','position','ref','alt'))
  m=m[abs(ac/an-af_alt)<=.10]
  if(!nrow(m)){res[[length(res)+1]]=data.frame(id,tissue,n,gene=g,nsnps=0);next}
  stopifnot(max(m$an)/2==n)
  for(p in c(1e-5,1e-6)){
   invisible(capture.output(h<-coloc.abf(list(snp=m$rsid,beta=m$beta,varbeta=m$se^2,MAF=m$maf,type='quant',N=n),list(snp=m$rsid,beta=m$by1,varbeta=m$sebeta^2,type='cc',N=454456,s=4180/454456),p1=1e-4,p2=1e-4,p12=p)))
   res[[length(res)+1]]=data.frame(id,tissue,n,gene=g,minP=min(m$pvalue),min_gwas=min(m$py),p12=p,t(h$summary))
  }
 }
}
r=rbindlist(res,fill=TRUE)
print(r[p12==1e-5,.(tissue,gene,nsnps,minP,PP.H2.abf,PP.H4.abf)])
fwrite(r,'analysis/vascular.csv')
