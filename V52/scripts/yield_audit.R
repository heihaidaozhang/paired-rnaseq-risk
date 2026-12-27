# Direct computation from per-gene score differences. Independent of the affine formula.
# The script uses only the distributed historical and target labels.
audit.yield <- function(){
  A <- read.csv("results/yield_panels.csv")
  B <- read.csv("results/yield_summary.csv")
  stopifnot(nrow(A)==624,nrow(B)==16)
  F <- as.matrix(read.delim("replay/origin.tsv.gz"))
  checked <- c()
  for(i in seq_len(nrow(B))){
    b <- B[i,]
    key <- paste0(b$study,switch(b$view,atopic="A",psoriasis="P",mixed="M",""))
    X <- read.delim(paste0("replay/target",key,".tsv.gz"))
    take <- X$row
    M <- nrow(X)
    P <- F[take,1:14]
    H <- F[take,15:28]
    C <- if(b$benchmark=="own")colMeans(P) else sapply(1:14,function(i)mean(H[,-i]))
    # Compare the score contribution with a zero or a one at each gene.
    loss <- function(I) rowMeans((matrix(C,nrow=M,ncol=14,byrow=TRUE)-I)^2-(P-I)^2)
    z <- loss(0)
    w <- loss(1)
    per <- w-z
    upper <- c(mean(z),mean(z)+cumsum(sort(per,decreasing=TRUE))/M)
    wins <- which(upper>1e-14)-1L
    if(!length(wins)){
      stopifnot(is.na(b$smallestWinCount),is.na(b$largestWinCount))
    } else stopifnot(identical(as.integer(wins),seq.int(b$smallestWinCount,b$largestWinCount)))
    low.order <- order(per)
    high.order <- rev(low.order)
    panel <- t(sapply(seq_len(ncol(X)-1L),function(j){
      y <- X[,1L+j]
      k <- sum(y)
      extreme <- function(ord){
        y.alt <- numeric(M)
        y.alt[ord[seq_len(k)]] <- 1
        mean(loss(y.alt))
      }
      c(events=k,observedGain=mean(loss(y)),lowerLimit=extreme(low.order),upperLimit=extreme(high.order))
    }))
    a <- A[A$study==b$study & A$view==b$view & A$benchmark==b$benchmark,]
    a <- a[order(a$draw,a$panel),]
    stopifnot(nrow(a)==24*b$panels,M==b$mapped,all(as.logical(a$cannotWin)==(panel[,4]<=1e-14)))
    bydraw <- rowsum(panel,rep(1:24,each=b$panels))/b$panels
    expected <- c(intercept=mean(z),firstRate=bydraw[1,1]/M,firstGain=bydraw[1,2],
                  lowerLimit=bydraw[1,3],upperLimit=bydraw[1,4],upperMin=min(bydraw[,4]),upperMax=max(bydraw[,4]),
                  cannotWinDraws=sum(bydraw[,4]<=1e-14),mustWinDraws=sum(bydraw[,3]>1e-14),outcomeWins=sum(bydraw[,2]>1e-14))
    names(expected) <- sub("\\..*","",names(expected))
    err <- max(abs(as.numeric(b[,names(expected)])-expected),abs(as.matrix(a[,colnames(panel)])-panel))
    checked <- c(checked,err)
  }
  add("all","fixed-count Brier bounds",nrow(A),checked)
}
audit.yield()
