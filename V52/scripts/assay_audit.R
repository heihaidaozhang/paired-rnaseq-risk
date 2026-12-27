# Numerical reproduction of sentinel fits using a separately parameterised paired design.
# Does not import the locked assay script. Reuses exactly the two frozen statistical packages.
.libPaths("lib")
suppressPackageStartupMessages(library(edgeR))
stopifnot(packageVersion("edgeR")=="4.4.1",packageVersion("limma")=="3.62.1")
args<-commandArgs(TRUE)
one<-function(e,k,stage,tag,alternate){
   id<-paste0(stage,e,'_',tag,'_',if(stage=='main')'both' else 'q')
   elements<-readLines(file.path('ext',paste0(stage,e,'.txt')))
   who<-strsplit(elements[startsWith(elements,paste0(tag,' '))]," ")[[1]]
   pairs<-rev(as.integer(who[-1]))
   if(!alternate)pairs<-rev(pairs)
   m<-length(pairs)
   stopifnot(identical(who[[1]],tag),m==if(grepl("P[0-7]$",tag)&&stage=="main")18L else 12L)
   # Interleave the two arms, with the negative arm first.
   n<-ncol(k)/2
   count<-k[,as.vector(rbind(n+pairs,pairs))]
   if(!alternate)count<-k[,c(pairs,n+pairs)]
   D<-nrow(count)
   mask<-scan(paste0("exclude",e,".txt"),quiet=TRUE)
   if(grepl("Y",tag))count[mask,]<-0
   depth<-colSums(count)
   sel<-rowSums(1e6*count>=rep(depth,each=D))>=m
   y<-edgeR::DGEList(counts=count[sel,,drop=FALSE])
   y<-edgeR::calcNormFactors(y,method='TMM')
   design<-cbind(kronecker(diag(m),matrix(1,2,1)),rep(c(-.5,.5),m))
   if(!alternate){
     # Reconstruct the original parametrisation by hand, no model.matrix.
     I2<-rbind(diag(m),diag(m))
     design<-cbind(1,I2[,-1],rep(c(1,0),each=m))
   }
   colnames(design)<-c(paste0("individual",seq_len(m)),"difference")
   z<-edgeR::glmQLFit(y,design=design,legacy=FALSE)
   a<-edgeR::glmQLFTest(z,contrast=c(rep(0,m),1))$table
   if(!alternate)a<-edgeR::glmQLFTest(z,coef=ncol(design))$table
   adjust<-function(p){
      ord<-order(p);q<-numeric(length(p))
      q[ord]<-pmin(1,rev(cummin(rev(p[ord]*length(p)/seq_along(p)))))
      q
   }
   stat<-cbind(adjust(a$PValue),a$logFC,sign(a$logFC)*sqrt(pmax(0,a$F)))
   if(stage=="main"){
      v<-limma::voom(y,design=design,plot=FALSE)
      model<-limma::eBayes(limma::lmFit(v,design))
      stat<-cbind(stat,adjust(model$p.value[,m+1]),model$coefficients[,m+1],model$t[,m+1])
   }
   orig<-matrix(readBin(file.path("fit",paste0(id,".bin")),what='double',n=D*ncol(stat)),nrow=D)
   stopifnot(all(orig[!sel,1]==1),all(orig[!sel,2]==0))
   actual<-orig[sel,,drop=FALSE]
   err<-abs(actual-stat)
   flips<-sum(sapply(c(.01,.05,.10),function(alpha)sum(((actual[,1]<=alpha)*sign(actual[,2]))!=((stat[,1]<=alpha)*sign(stat[,2])))))
   tested<-which(sel)
   kept<-sum(!tested%in%mask&stat[,1]<=.05&stat[,2]!=0)
   r<-data.frame(alternate=alternate,study=e,stage=stage,job=tag,pairs=m,filtered=sum(sel),min_q=min(stat[,1]),hits_05=kept,minimum_library=min(depth),maximum_library=max(depth),max_q_error=max(err[,1]),max_stat_error=max(err),QL_decision_mismatches=flips)
   print(r,row.names=FALSE)
   r
}
out<-list()
for(e in (if(length(args))args else c("193677","177040","137143","141221","116006","244679","283313","306437","137430","141571","65832"))){
 v<-scan(file.path('ext',paste0(e,'.cfg')),quiet=TRUE)
 k<-matrix(readBin(file.path("ext",paste0(e,".bin")),what="integer",n=2*v[3]*v[4],endian="little"),nrow=v[4])
 if(e%in%c("244679","283313","306437","137430","141571","65832")){
    tags<-switch(e,"244679"=c("0Y0","0Y1"),"283313"="0Y0","306437"=c("M0Y0","M0Y1","P0Y0","A0Y0"),"137430"=c("0Y0","0Y1","0Y2"),"141571"=c("0Y0","0Y1"),"65832"="0Y0")
    for(v in tags)for(mode in c(FALSE,TRUE))out[[length(out)+1]]<-one(e,k,"bridge",v,mode)
 }else{
    for(v in c("0D","0P0","0Y0"))for(mode in c(FALSE,TRUE))out[[length(out)+1]]<-one(e,k,"main",v,mode)
 }
 rm(k);invisible(gc())
}
a<-do.call(rbind,out)
a$pass<-a$max_q_error<1e-6 & a$max_stat_error<1e-5 & a$QL_decision_mismatches==0
write.csv(a,if(length(args))'checks/sentinel_partial.csv' else 'checks/sentinel.csv',row.names=FALSE)
print(table(a$alternate,a$pass))
a<-a[!a$alternate,]
stopifnot(all(is.finite(a$max_q_error)),max(a$max_q_error)<1e-6,max(a$max_stat_error)<1e-5,all(a$QL_decision_mismatches==0))
cat('PASS original encoding. Check alternate=TRUE separately for numerical drift.\n')
