# Post hoc, first skin panels only. Retain p-values locally and check QL validity.
.libPaths("lib")
suppressPackageStartupMessages(library(edgeR))
stopifnot(packageVersion("edgeR")=="4.4.1",packageVersion("limma")=="3.62.1")
dir.create("work",showWarnings=FALSE)
dir.create("checks",showWarnings=FALSE)
pool<-list()
for(e in c("154200","244679","283313","306437","137430","141571","65832")){
   cfg<-scan(sprintf("ext/%s.cfg",e),quiet=TRUE)
   n<-cfg[3];g<-cfg[4]
   mat<-matrix(readBin(sprintf("ext/%s.bin",e),'integer',n=2*n*g,endian="little"),nrow=g)
   mask<-scan(paste0("exclude",e,".txt"),quiet=TRUE)
   stage<-if(e=="154200")'hist' else 'bridge'
   mode<-if(e=="154200")'both' else 'q'
   jobs<-readLines(sprintf("ext/%s%s.txt",stage,e))
   pick<-if(stage=="hist")"^Y[0-9]+ " else "^[MPA]?0Y[0-9]+ "
   tags<-jobs[grepl(pick,jobs)]
   for(s in tags){
      tok<-strsplit(s," ")[[1]]
      idx<-as.integer(tok[-1]);stopifnot(length(unique(idx))==12)
      z<-mat[,c(idx,n+idx)]
      z[mask,]<-0
      keep<-rowSums(edgeR::cpm(z)>=1)>=12L
      u<-calcNormFactors(DGEList(z[keep,,drop=FALSE]),method="TMM")
      patient<-factor(rep(seq_len(12),2));contrast<-rep(1:0,each=12)
      design<-model.matrix(~patient+contrast)
      obj<-glmQLFTest(glmQLFit(u,design,legacy=FALSE),coef=13)$table
      stopifnot(all(is.finite(obj$PValue)))
      q<-p.adjust(obj$PValue,"BH")
      b<-sum(q<=.05)
      crit<-.05*b/length(q)
      stopifnot(identical(as.logical(obj$PValue<=crit),as.logical(q<=.05)))
      base<-sprintf("fit/%s%s_%s_%s.bin",stage,e,tok[1],mode)
      old<-matrix(readBin(base,"double",n=g*2,endian="little"),nrow=g)
      stopifnot(all(old[!keep,1]==1),all(old[!keep,2]==0))
      err<-max(abs(old[keep,1]-q))
      stopifnot(err<1e-10,all(sign(obj$logFC)==sign(old[keep,2])),all((old[keep,1]<=.05)==(q<=.05)))
      buf<-matrix(0,nrow=g,ncol=2)
      buf[,1]<-1
      buf[keep,1]<-obj$PValue
      buf[keep,2]<-sign(obj$logFC)
      writeBin(as.double(buf),sprintf("work/boundary%s_%s.bin",e,tok[1]),endian="little")
      pool[[length(pool)+1L]]<-data.frame(study=e,tag=tok[1],tested=length(q),rejections=b,critical=crit,error=err)
      cat(e,tok[1],length(q),b,err,"\n")
   }
   rm(mat);invisible(gc())
}
v<-do.call(rbind,pool)
stopifnot(nrow(v)==27L)
write.csv(v,"checks/bh_fit.csv",row.names=FALSE)
cat("All 27 fits verified against original BH decisions.\n")
