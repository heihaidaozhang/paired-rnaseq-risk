# A block is a vector of patient indices in pilot-first order.
paired_counts <- function(end, start, discovery, blocks, mask=integer(),
                          selection=.05, validation=.05) {
    if(!requireNamespace("edgeR",quietly=TRUE)) stop("Install edgeR >= 4.4.1 first")
    if(!is.matrix(end) || !is.matrix(start) || !is.numeric(end) ||
       !is.numeric(start) || !identical(dimnames(end),dimnames(start)) ||
       !identical(dim(end),dim(start)) || is.null(colnames(end)) ||
       is.null(rownames(end)) || anyDuplicated(colnames(end)) ||
       anyNA(colnames(end)) || any(colnames(end)==""))
        stop("Match rows and unique participant column labels across conditions")
    if(any(!is.finite(end)) || any(!is.finite(start)) ||
       min(end,start)<0 || any(colSums(end)==0) || any(colSums(start)==0))
        stop("Counts must be finite and nonnegative with nonzero library sizes")
    if(!is.list(blocks) || length(blocks)<2L || length(discovery)!=12L ||
       any(lengths(blocks)!=12L)) stop("Use 12 discovery pairs and at least two 12-pair blocks")
    ids <- c(discovery,unlist(blocks,use.names=FALSE))
    valid <- function(x,n) is.numeric(x) && all(is.finite(x) & x>=1 & x<=n & x==floor(x))
    if(!valid(ids,ncol(end)) || anyDuplicated(ids) || !valid(mask,nrow(end)))
        stop("Check index bounds and disjoint participant assignments")
    if(length(selection)!=1L || length(validation)!=1L ||
       !is.finite(selection+validation) || min(selection,validation)<=0 ||
       max(selection,validation)>1) stop("Invalid thresholds")
    fit <- function(j, outcome=FALSE) {
        j <- sort(j); n <- length(j)
        y <- cbind(end[,j,drop=FALSE],start[,j,drop=FALSE])
        colnames(y) <- paste0(rep(c("end_", "start_"),each=n),colnames(y))
        if(outcome && length(mask)) y[mask,] <- 0
        if(any(colSums(y)==0)) stop("Mask removed a library")
        ok <- rowSums(edgeR::cpm(y)>=1)>=n
        res <- matrix(0,nrow(y),3L)
        res[,1] <- 1
        if(!any(ok)) return(res)
        id <- factor(rep(seq_len(n),2)); tissue <- rep(1:0,each=n)
        design <- stats::model.matrix(~id+tissue)
        y <- edgeR::calcNormFactors(edgeR::DGEList(y[ok,,drop=FALSE]))
        model <- edgeR::glmQLFit(y,design,legacy=FALSE)
        tt <- edgeR::glmQLFTest(model,coef=n+1L)$table
        res[ok,] <- cbind(stats::p.adjust(tt$PValue,"BH"),tt$logFC,
                          sign(tt$logFC)*sqrt(pmax(tt$F,0)))
        res[!is.finite(res[,1]),1] <- 1
        res[!is.finite(res)] <- 0
        res
    }
    d <- fit(discovery)
    ix <- setdiff(which(d[,1]<=selection & d[,2]!=0),mask)
    if(!length(ix)) return(list(rows=0L,assessment=pair_risk(NULL,NULL,0)))
    sg <- sign(d[ix,2])
    h <- vapply(blocks,function(j) {
        z <- fit(c(discovery,j[1:6]))[ix,3]*sg
        y <- fit(j,TRUE)[ix,,drop=FALSE]
        c(p=mean(stats::plogis(-2.9197880475487454+.7340060990725358*
                              pmax(-12,pmin(12,z)))),
          y=mean(y[,1]<=validation & sg*y[,2]>0))
    },numeric(2))
    list(rows=length(ix),p=h[1,],y=h[2,],assessment=pair_risk(h[1,],h[2,],length(ix)))
}


