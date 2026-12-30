# Synthetic and user matrices arrive with anonymous, integer-indexed rows and columns.
suppressPackageStartupMessages(library(edgeR))
if (packageVersion("edgeR") < "4.4.1") stop("edgeR >=4.4.1 required")
params <- commandArgs(TRUE)
path <- function(x) file.path(params[1L], x)
fdr <- as.numeric(params[2L])
effect <- as.numeric(params[3L])
X <- as.matrix(read.table(path("counts.tsv"), header=FALSE, sep="\t", colClasses="numeric"))
n <- ncol(X)/2L
scored <- read.table(path("genes.tsv"),header=FALSE,sep="\t",colClasses="integer")
plans <- strsplit(readLines(path("jobs.tsv")), "\t", fixed=TRUE)
if (any(colSums(X)<=0) || n!=floor(n)) stop("invalid paired libraries")
dest <- file(path("calls.txt"),"w")
for (record in plans) {
    ix <- as.integer(record)
    m <- length(ix)
    stopifnot(m>=3L, min(ix)>0L, max(ix)<=n, !anyDuplicated(ix))
    z <- X[,c(ix,n+ix),drop=FALSE]
    keep <- rowSums(cpm(z)>=1)>=m
    if (sum(keep)<2L) stop("too few genes pass the expression filter")
    z <- z[keep,,drop=FALSE]
    if (any(colSums(z)<=0)) stop("an empty library remains after filtering")
    y <- calcNormFactors(DGEList(counts=z),method="TMM")
    pair <- factor(rep(seq_len(m),2))
    iscase <- rep(c(1,0),each=m)
    design <- model.matrix(~pair+iscase)
    fit <- glmQLFit(y,design,legacy=FALSE)
    res <- glmQLFTest(fit,coef="iscase")$table
    if (any(!is.finite(res$logFC)) || any(!is.finite(res$PValue))) stop("nonfinite GLM results")
    qualified <- integer(nrow(X))
    qualified[keep] <- sign(res$logFC)*(abs(res$logFC)>=effect)*(p.adjust(res$PValue,"BH")<=fdr)
    calls <- qualified[scored[[1L]]]==scored[[2L]]
    writeLines(paste0(as.integer(calls), collapse=""),dest)
}
close(dest)
writeLines(c(R.version.string, as.character(packageVersion("edgeR")), as.character(packageVersion("limma"))),
           path("version.txt"))

