# Refit only the first partition to recover raw p, which cannot be inferred from adjusted p.
.libPaths('lib')
suppressPackageStartupMessages(library(edgeR))
stopifnot(packageVersion('edgeR')=='4.4.1',packageVersion('limma')=='3.62.1')
args=commandArgs(TRUE)
root=Sys.getenv('BASE49','../Panel投稿复核V49/reproduction')
dir.create('pvalues',showWarnings=FALSE)
for(e in args[-(1:2)]){
 old=e %in% c('154200','201284','190923','96783')
 folder=if(old)root else '.'
 f=file.path(folder,'ext',e)
 cfg=scan(paste0(f,'.cfg'),what='',quiet=TRUE)
 n=as.integer(cfg[3]);d=as.integer(cfg[4]);m=(n-12)%/%12
 vals=readBin(paste0(f,'.bin'),if(e=='201284')double() else integer(),n=2*n*d)
 X=matrix(vals,nrow=d)
 mask=scan(paste0('exclude',e,'.txt'),quiet=TRUE)
 S=readLines(paste0(f,'.sets'))
 for(i in seq_len(m)){
  if((i-1)%%as.integer(args[1])!=as.integer(args[2]))next
  j=as.integer(cfg[2])+i
  chosen=as.integer(strsplit(S[j],' ')[[1]])
  a=X[,c(chosen,n+chosen)]
  a[mask,]=0L
  ok=rowSums(cpm(a)>=1)>=12
  b=calcNormFactors(DGEList(a[ok,]),method='TMM')
  participant=factor(rep(1:12,2));contrast=rep(1:0,each=12)
  fit=glmQLFit(b,model.matrix(~participant+contrast),legacy=FALSE)
  tab=glmQLFTest(fit,coef=13)$table
  raw=rep(1,d);raw[ok]=tab$PValue
  q=rep(1,d);q[ok]=p.adjust(tab$PValue,'BH')
  ref=readBin(file.path(folder,'fit',paste0(e,'_',j,'q.bin')),double(),n=d)
  stopifnot(length(ref)==d,all(is.finite(raw)),max(abs(ref-q))<1e-9)
  writeBin(raw,file.path('pvalues',paste0(e,'_',i,'.bin')))
  cat(e,i,'PASS\n')
 }
}
