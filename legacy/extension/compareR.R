source('pairRisk/R/pair_risk.R')
x=read.csv('cache/blocks.csv',check.names=FALSE)
l=read.csv('results/loss.csv')
t=read.csv('results/trained.csv')
m=read.csv('results/moment.csv')
x=x[x$rows>0,]
stopifnot(nrow(x)==nrow(l),nrow(x)==nrow(t))
err=numeric(nrow(x))
for(i in seq_len(nrow(x))){
 k=seq_len(x$m[i])-1
 p=as.numeric(x[i,paste0('p',k)])
 y=as.numeric(x[i,paste0('y',k)])
 a=pair_risk(p,y,x$rows[i])
 stopifnot(l$study[i]==x$study[i],l$draw[i]==x$draw[i])
 err[i]=max(abs(c(a$gain2-l$gain[i],a$split-c(t$prediction[i],t$gain[i]),
                 a$coefficient-as.numeric(m[i,c('v2','L','C')]),
                 a$loss2-as.numeric(l[i,names(a$loss2)]))))
}
stopifnot(max(err)<1e-11)
cat('PASS',length(err),'sets with maximum absolute difference',max(err),'\n')
