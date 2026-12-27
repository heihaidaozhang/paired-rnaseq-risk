.libPaths("lib")
suppressPackageStartupMessages(library(edgeR))
stopifnot(packageVersion("edgeR")=="4.4.1",packageVersion("limma")=="3.62.1")
args=commandArgs(TRUE)
stage=args[1]; worker=as.integer(args[2]); total=as.integer(args[3]); mode=args[4]
if(mode=="ds")suppressPackageStartupMessages(library(DESeq2))
runstudy=function(e){
  cfg=scan(paste0("ext/",e,".cfg"),what="",quiet=TRUE)
  n=as.integer(cfg[3]);d=as.integer(cfg[4])
  raw=readBin(paste0("ext/",e,".bin"),if(e=="201284")double() else integer(),n=2*n*d)
  stopifnot(length(raw)==2*n*d)
  X=matrix(raw,nrow=d)
  mask=scan(paste0("exclude",e,".txt"),quiet=TRUE)
  jobs=readLines(paste0("ext/",stage,e,".txt"))
  for(j in seq_along(jobs)){
    if((j-1)%%total!=worker)next
    tok=strsplit(jobs[j]," ")[[1]];filename=paste0("fit/",stage,e,"_",tok[1],"_",mode)
    if(file.exists(paste0(filename,".ok")))next
    ix=as.integer(tok[-1]);m=length(ix)
    stopifnot(all(ix<=n),all(ix>0),stage=="boot"||length(unique(ix))==m)
    counts=X[,c(ix,n+ix)]
    if(grepl("Y",tok[1]))counts[mask,]=0
    keep=rowSums(cpm(counts)>=1)>=m
    a=counts[keep,,drop=FALSE]
    patient=factor(rep(seq_len(m),2));contrast=rep(1:0,each=m)
    design=model.matrix(~patient+contrast)
    put=function(p,lf,z){
      ans=matrix(0,d,3);ans[,1]=1
      ans[keep,]=cbind(p.adjust(p,"BH"),lf,z)
      ans[!is.finite(ans[,1]),1]=1;ans[!is.finite(ans)]=0
      ans
    }
    if(mode=="ds"){
      stopifnot(all(a==round(a)))
      meta=data.frame(patient=patient,contrast=factor(contrast))
      set.seed(51001)
      obj=DESeqDataSetFromMatrix(a,meta,~patient+contrast)
      fit=DESeq(obj,quiet=TRUE,minReplicatesForReplace=Inf)
      rr=results(fit,contrast=c("contrast","1","0"),cooksCutoff=FALSE,independentFiltering=FALSE)
      ans=put(rr$pvalue,rr$log2FoldChange,rr$stat)
    }else{
      y=calcNormFactors(DGEList(a),method="TMM")
      q=glmQLFTest(glmQLFit(y,design,legacy=FALSE),coef=m+1)$table
      ans=put(q$PValue,q$logFC,sign(q$logFC)*sqrt(pmax(q$F,0)))
      if(mode=="both"){
        v=voom(y,design,plot=FALSE); lm=eBayes(lmFit(v,design))
        ans=cbind(ans,put(lm$p.value[,m+1],lm$coefficients[,m+1],lm$t[,m+1]))
      }
    }
    writeBin(as.double(ans),paste0(filename,".bin"))
    writeLines(paste(e,tok[1],m,sum(keep),sum(ans[,1]<=.05)),paste0(filename,".ok"))
    cat(j,e,tok[1],format(Sys.time()),"\n")
  }
}
for(e in args[-(1:4)])runstudy(e)
cat("PASS\n")

