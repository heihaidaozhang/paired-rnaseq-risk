# Read completed V55 files without altering them. Keep tables of per-gene data private.
args <- commandArgs(TRUE)
base <- normalizePath(args[1], mustWork=TRUE)
.libPaths(c(file.path(base,"lib"), .libPaths()))
suppressPackageStartupMessages(library(edgeR))
stopifnot(packageVersion("edgeR")=="4.4.1",packageVersion("limma")=="3.62.1")
workers <- as.integer(args[3])
worker <- as.integer(args[2])
extra <- length(args)>3 && args[4]=="extra"
thin <- function(v,total){
  # One sequential draw without replacement from deposited integer units.
  x <- which(v>0)
  z <- as.numeric(v[x])
  more <- sum(z)-cumsum(z)
  stopifnot(total<=sum(z))
  result <- integer(length(v))
  for(i in seq_along(x)){
    if(total==0)break
    result[x[i]] <- rhyper(1,z[i],more[i],total)
    total <- total-result[x[i]]
  }
  stopifnot(total==0)
  result
}
dir.create("private", showWarnings=FALSE)
for(e in c("330551","193309","151243","155176","311770")){
  cfg <- scan(file.path(base,"ext",paste0(e,".cfg")),what="",quiet=TRUE)
  n <- as.integer(cfg[3])
  d <- as.integer(cfg[4])
  raw <- readBin(file.path(base,"ext",paste0(e,".bin")),integer(),n=2*n*d)
  stopifnot(length(raw)==2*n*d)
  X <- matrix(raw,nrow=d)
  mask <- scan(file.path(base,paste0("exclude",e,".txt")),quiet=TRUE)
  jobs <- readLines(file.path(base,"ext",paste0("validation",e,".txt")))
  nstrict <- 0
  if(extra){
    strict <- if (e %in% c("330551","193309")) readLines(file.path("private",paste0("strict",e,".txt"))) else character()
    nstrict <- length(strict)
    jobs <- c(strict,rep(jobs[1],3))
  }
  for (j in seq_along(jobs)){
    if ((j-1)%%workers != worker) next
    tok <- strsplit(jobs[j]," ")[[1]]
    ix <- as.integer(tok[-1])
    m <- length(ix)
    stopifnot(m==12,all(ix<=n),all(ix>0),length(unique(ix))==m)
    counts <- X[,c(ix,n+ix)]
    counts[mask,] <- 0
    if(extra && j>nstrict){
      set.seed(as.integer(e)+560000L+100L*(j-nstrict))
      counts <- apply(counts,2,thin,total=1500000)
      stopifnot(all(colSums(counts)==1500000))
    }
    keep <- rowSums(cpm(counts)>=1)>=m
    a <- counts[keep,,drop=FALSE]
    patient <- factor(rep(seq_len(m),2))
    contrast <- rep(1:0,each=m)
    design <- model.matrix(~patient+contrast)
    y <- calcNormFactors(DGEList(a),method="TMM")
    q <- glmQLFTest(glmQLFit(y,design,legacy=FALSE),coef=m+1)$table
    stopifnot(all(is.finite(q$PValue)),all(is.finite(q$logFC)))
    if(!extra){
    ref <- matrix(readBin(file.path(base,"fit",paste0("validation",e,"_",tok[1],"_q.bin")),double(),n=d*3),nrow=d)
    stopifnot(max(abs(ref[keep,1]-p.adjust(q$PValue,"BH")))<1e-8,max(abs(ref[keep,2]-q$logFC))<1e-8)
    }
    out <- matrix(NA_real_,d,3)
    out[keep,] <- cbind(q$PValue,q$logFC,q$logCPM)
    writeBin(as.double(out),file.path("private",paste0(if(extra) "x" else "",e,"_",j,".bin")),endian="little")
    cat(e,j,sum(keep),sum(p.adjust(q$PValue,"BH")<=.05),"\n")
  }
}
cat("PASS\n")
