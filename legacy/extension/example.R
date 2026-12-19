# Run with Rscript example.R in Additional file 4. Example uses one archival partition.
source("pairRisk/R/pair_risk.R")
x <- read.csv("cache/blocks.csv")
x <- subset(x, role != "redraw" & alpha == .05 & endpoint == "edgeR" & draw == 1)
for (j in seq_len(nrow(x))) {
    a <- x[j,]
    i <- seq_len(a$m)-1
    p <- as.numeric(a[paste0("p",i)])
    y <- as.numeric(a[paste0("y",i)])
    fit <- pair_risk(p, y, a$rows)
    cat("\nGSE", a$study, "  ", fit$status, "\n", sep="")
    if (a$rows == 0L) next
    print(c(nextPanel=pair_risk(p,y,a$rows,"next")$estimate,
            meanFraction=fit$estimate, projected=max(fit$estimate,0)))
    print(fit$loss2)
    print(fit$split)
}

