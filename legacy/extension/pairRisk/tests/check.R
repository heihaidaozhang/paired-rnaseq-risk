library(pairRisk)
stopifnot(is.na(pair_risk(NULL,NULL,0)$estimate))
stopifnot(inherits(try(pair_risk(1,0,3),silent=TRUE),"try-error"))
set.seed(50)
for (m in c(4,6,8,12)) {
    p <- runif(m);y <- runif(m)
    x <- pair_risk(p,y,10)
    stopifnot(abs(x$raw-x$signed-var(y))<1e-12)
    for (k in 2:(m-2)) {
        a <- combn(m,k,function(i) {
            B <- function(i) {
              q <- outer(p[i],y[i],"-")^2
              mean(q[row(q)!=col(q)])
            }
            J <- setdiff(seq_len(m),i)
            H <- B(J)-var(y[J])
            (B(i)-H)^2-(B(i)-var(y[i])-H)^2
        })
        stopifnot(abs(x$curve$gain[k-1]-mean(a))<1e-12)
    }
}

