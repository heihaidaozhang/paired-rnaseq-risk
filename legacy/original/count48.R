.libPaths('lib')
suppressPackageStartupMessages(library(edgeR))
set.seed(390001)
args=commandArgs(TRUE); stage=args[1];workers=as.integer(args[2]);es=args[-(1:2)]
ds=stage %in% c("D40","trainingD","pilotD","checksD")
if(ds)suppressPackageStartupMessages(library(DESeq2))
dir.create("fit",showWarnings=FALSE)
options(warn=1)
inputs=lapply(es,function(e){
 f=paste0("ext/",e)
 cn=scan(paste0(f,".cfg"),what="",quiet=TRUE)
 N=as.integer(cn[3]);d=as.integer(cn[4])
 ix=scan(paste0(f,".ix"),quiet=TRUE)
 S=lapply(readLines(paste0(f,".sets")),function(l)as.integer(strsplit(l," ")[[1]]))
 a=matrix(readBin(paste0(f,".bin"),if(e=="201284")double() else integer(),n=2*N*d),nrow=d)
 stopifnot(ncol(a)==2*N,length(S)==as.integer(cn[6]))
 list(e=e,x=a,N=N,ix=ix,S=S,b=as.integer(cn[2]))
})
jobs=do.call(rbind,lapply(seq_along(inputs),function(k){
 z=inputs[[k]];I=seq_along(z$S)
 if(stage %in% c("trainingD","pilotD","pilotQ"))I=1:3
 if(stage=="checksD")I=4:7
 if(stage=="panels")I=I[I>z$b]
 if(stage=="inputs")I=I[I<=z$b]
 if(stage=="D40")I=1
 cbind(k,I)
}))
jobs=jobs[(seq_len(nrow(jobs))-1)%%as.integer(Sys.getenv("WORKERS"))==as.integer(Sys.getenv("WORKER")),,drop=FALSE]
stopifnot(packageVersion("edgeR")=="4.4.1",packageVersion("limma")=="3.62.1")
run=function(h){
 k=jobs[h,1];i=jobs[h,2];z=inputs[[k]]
 path=paste0("fit/",z$e,"_",i,if(ds)"d" else "q")
 if(file.exists(paste0(path,".ok")))return(0)
 j=z$S[[i]];n=length(j)
 stopifnot(length(unique(j))==n,n>=3)
 a=z$x[,c(j,j+z$N)]
 if(stage=="panels")a[scan(paste0("exclude",z$e,".txt"),quiet=TRUE),]=0L
 patient=factor(rep(seq_len(n),2))
 tissue=rep(1:0,each=n)
 X=model.matrix(~patient+tissue)
 stopifnot(qr(X)$rank==n+1,all(colnames(X)[n+1]=="tissue"))
 keep=rowSums(cpm(a)>=1)>=n
 a=a[keep,,drop=FALSE]
 pos=match(z$ix,which(keep))
 get=function(p,lf,stat){
  y=cbind(p.adjust(p,"BH"),lf,stat)[pos,,drop=FALSE]
  y[is.na(pos),]=matrix(c(1,0,0),nrow=sum(is.na(pos)),ncol=3,byrow=TRUE)
  y[!is.finite(y[,1]),1]=1
  y[!is.finite(y)]=0
  y
 }
 if(ds){
  meta=data.frame(patient=patient,tissue=factor(tissue))
  dds=DESeqDataSetFromMatrix(a,meta,~patient+tissue)
  dds=DESeq(dds,quiet=TRUE,minReplicatesForReplace=Inf)
  rr=results(dds,contrast=c("tissue","1","0"),cooksCutoff=FALSE,independentFiltering=FALSE)
  res=get(rr$pvalue,rr$log2FoldChange,rr$stat)
 }else{
  y=calcNormFactors(DGEList(a),method="TMM")
  f=glmQLFit(y,X,legacy=FALSE)
  q=glmQLFTest(f,coef=n+1)$table
  v=voom(y,X,plot=FALSE)
  l=eBayes(lmFit(v,X))
  res=cbind(get(q$PValue,q$logFC,sign(q$logFC)*sqrt(pmax(0,q$F))),get(l$p.value[,n+1],l$coefficients[,n+1],l$t[,n+1]))
 }
 stopifnot(nrow(res)==length(z$ix),all(is.finite(res)))
 writeBin(as.double(res),paste0(path,".bin"))
 writeLines(paste(z$e,i,n,sum(keep),sum(!is.na(pos)),sum(res[,1]<=.05)),paste0(path,".ok"))
 if(TRUE)cat(z$e,i,format(Sys.time()),"\n")
 1
}
print(sessionInfo())
ans=parallel::mclapply(seq_len(nrow(jobs)),function(h)try(run(h),silent=FALSE),mc.cores=workers)
bad=which(vapply(ans,function(x)!is.numeric(x),logical(1)))
if(length(bad)){print(head(ans[bad],2));stop("failed count fits")}
cat("PASS",nrow(jobs),"\n")

