.libPaths("lib")
suppressPackageStartupMessages(library(edgeR))
stopifnot(packageVersion("edgeR")=="4.4.1")
options(digits=10)
out=list()
for(e in c("154200","190923","201284","96783")){
  prefix=paste0("ext/",e)
  cfg=scan(paste0(prefix,".cfg"),what="",quiet=TRUE)
  d=as.integer(cfg[4]);n=as.integer(cfg[3]);ninput=as.integer(cfg[2])
  a=matrix(readBin(paste0(prefix,".bin"),if(e=="201284")double() else integer(),n=2*d*n),nrow=d)
  x=scan(paste0("exclude",e,".txt"),quiet=TRUE)
  st=readLines(paste0(prefix,".sets"))
  for(i in c(1,2,ninput+1,ninput+2)){
    code=paste0("fit/",e,"_",i,"q")
    if("--wait" %in% commandArgs(TRUE)){
      for(j in seq_len(2400)){if(file.exists(paste0(code,".ok")))break
        Sys.sleep(2)}
    }
    stopifnot(file.exists(paste0(code,".ok")))
    id=as.integer(strsplit(st[i]," ")[[1]])
    m=length(id)
    rows=if(i<=ninput)seq_len(d) else setdiff(seq_len(d),x)
    dat=a[rows,c(id,id+n)]
    keep=rowSums(t(t(dat)/colSums(dat))*1e6>=1)>=m
    ids=rows[keep]
    X=cbind(diag(m)[rep(seq_len(m),2),],rep(c(1,0),each=m))
    g=calcNormFactors(DGEList(dat[keep,]))
    r=glmQLFTest(glmQLFit(g,X,legacy=FALSE),coef=m+1)$table
    v=eBayes(lmFit(voom(g,X,plot=FALSE),X))
    q=matrix(readBin(paste0(code,".bin"),double(),n=6*d),ncol=6)
    for(k in 1:2){
      j=if(k==1)1 else 4
      p=if(k==1)r$PValue else v$p.value[,m+1]
      l=if(k==1)r$logFC else v$coefficients[,m+1]
      signed=rep(0,d)
      signed[ids]=sign(l)*(p.adjust(p,"BH")<=.05)
      err=sum(signed!=sign(q[,j+1])*(q[,j]<=.05))
      stopifnot(err==0)
      out[[length(out)+1]]=data.frame(study=e,fit=i,endpoint=k,pairs=m,tested=length(ids),significant=sum(abs(signed)),mismatch=err)
    }
    cat(e,i,"OK\n")
  }
}
write.csv(do.call(rbind,out),"refit48.csv",row.names=FALSE)
cat("PASS 16 independent design fits\n")
