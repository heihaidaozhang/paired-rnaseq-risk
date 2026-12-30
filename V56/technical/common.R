base <- normalizePath(commandArgs(TRUE)[1],mustWork=TRUE)
.libPaths(c(file.path(base,"lib"), .libPaths()))
suppressPackageStartupMessages(library(edgeR))
stopifnot(packageVersion("edgeR")=="4.4.1",packageVersion("limma")=="3.62.1")
allrows <- read.csv("tables/scores.csv")
out <- list()
for (e in c("330551","193309","151243","155176","311770")){
  cfg <- scan(file.path(base,"ext",paste0(e,".cfg")),what="",quiet=TRUE)
  n <- as.integer(cfg[3])
  d <- as.integer(cfg[4])
  map <- read.table(paste0("private/map",e,".txt"))
  idx <- map[,1]
  sg <- map[,2]
  stopifnot(length(idx)==10484,sum(sg!=0)==3619)
  common <- allrows[allrows$study==e & allrows$scenario=="common" & allrows$method=="Projected",]
  for (j in 1:24){
    raw <- readBin(paste0("private/",e,"_",j,".bin"),double(),n=3*d,endian="little")
    p <- raw[idx]
    lf <- raw[idx+d]
    hits <- sum(p.adjust(p,"BH")<=0.05 & lf*sg>0)
    stopifnot(hits==common$hits[common$draw==j])
  }
  raw <- readBin(file.path(base,"ext",paste0(e,".bin")),integer(),n=2*n*d,endian="little")
  X <- matrix(raw,nrow=d)
  job <- readLines(file.path(base,"ext",paste0("validation",e,".txt")),n=1)
  ix <- as.integer(strsplit(job," ")[[1]][-1])
  counts <- X[idx,c(ix,n+ix)]
  stopifnot(length(ix)==12,all(rowSums(counts)>0))
  patient <- factor(rep(seq_len(12),2))
  lesion <- rep(1:0,each=12)
  design <- model.matrix(~patient+lesion)
  y <- calcNormFactors(DGEList(counts),method="TMM")
  fit <- glmQLFit(y,design,legacy=FALSE)
  tb <- glmQLFTest(fit,coef=13)$table
  flags <- p.adjust(tb$PValue,"BH")<=.05
  hits <- sum(flags & sg*tb$logFC>0)
  out[[e]] <- data.frame(study=e,tests=length(idx),scored=sum(sg!=0),common_hits=common$hits[common$draw==1],refit_hits=hits,refit_rate=hits/sum(sg!=0),refit_opposite=sum(flags & sg*tb$logFC<0))
  cat(e,hits,"checked\n")
}
write.csv(do.call(rbind,out),"tables/common_refit.csv",row.names=FALSE,quote=FALSE)
