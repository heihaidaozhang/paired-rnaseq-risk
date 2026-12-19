# Run after python demo51.py. These columns identify matching specimens, not patients' names.
.libPaths("lib")
source('pairRisk/R/pair_risk.R')
source('pairRisk/R/paired_counts.R')
f <- 'geo/GSE93326_LCM-RNA-Seq-RawCounts.txt.gz'
z <- read.delim(gzfile(f),check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
keys <- read.csv('demo_pairs.csv',stringsAsFactors=FALSE)
matrix_for <- function(x) {
    m <- as.matrix(z[,x,drop=FALSE])
    rownames(m) <- as.character(z[[1]])
    colnames(m) <- paste0("pair",seq_len(nrow(keys)))
    m
}
end <- matrix_for(keys$end)
start <- matrix_for(keys$start)
a <- as.matrix(read.csv("demo_layout.csv",header=FALSE))
mask <- scan('exclude93326.txt',quiet=TRUE)
res <- paired_counts(end,start,a[1,],lapply(2:5,function(i)a[i,]),mask)
print(res)
if(file.exists('cache/study.csv')) {
    x <- read.csv('cache/study.csv')
    x <- subset(x,study==93326 & role=="test" & selection==.05 & validation==.05 & draw==1)
    stopifnot(nrow(x)==1,res$rows==x$rows,
      max(abs(res$p-as.numeric(x[paste0("p",0:3)])))<1e-9,
      max(abs(res$y-as.numeric(x[paste0("y",0:3)])))<1e-9)
    cat("PASS matched the study input\n")
}

