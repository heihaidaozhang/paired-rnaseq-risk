# Independent metrics via R. No fitting or network required.
source('pairRisk/R/pair_risk.R')
x=read.csv('cache/study.csv')
a=read.csv('results/scores.csv')
x=subset(x,role!='boot' & rows>0)
a=subset(a,model=='QL')
keys=c('study','role','draw','selection','validation')
z=merge(x,a,by=keys)
stopifnot(nrow(z)==nrow(x),nrow(z)==nrow(a))
f=function(p,y) {
  raw=outer(p,y,'-')^2
  mean(raw[row(raw)!=col(raw)])
}
u=function(p,y) f(p,y)-var(y)
gain=function(p,y) {
  mean(combn(4,2,function(i){
    b=f(p[i],y[i]);h=u(p[-i],y[-i])
    (b-h)^2-(b-var(y[i])-h)^2
  }))
}
err=numeric(nrow(z))
for(i in seq_len(nrow(z))) {
  p=as.numeric(z[i,paste0('p',0:3)]);y=as.numeric(z[i,paste0('y',0:3)])
  v=gain(p,y);shift=gain(p+.01,y)
  err[i]=max(abs(v-z$gain[i]),abs(shift-v-.01*z$shiftSlope[i]))
}
stopifnot(max(err)<1e-11)
cat('PASS',length(err),'QL rows and additive shifts. Max residual',max(err),'\n')
# Independent complete enumeration of one six-block budget per archive.
fixed=read.csv('cache/fixed.csv')
scores=read.csv('results/budget_partition.csv')
for(e in unique(fixed$study)){
  r=subset(fixed,study==e & draw==1)
  n=r$m
  p=as.numeric(r[paste0('p',0:(n-1))]);y=as.numeric(r[paste0('y',0:(n-1))])
  # Each training fit is memoized across overlapping six-block choices.
  mem=new.env()
  z=combn(n,6,function(i) {
    h=u(p[-i],y[-i])
    vals=combn(i,4,function(j){
      idx=paste(j,collapse='.')
      if(is.null(mem[[idx]])){
        bd=combn(j,2,function(t){
          remain=setdiff(j,t)
          c(f(p[t],y[t])-u(p[remain],y[remain]),var(y[t]))
        })
        denom=mean(bd[2,]^2)
        num=mean(bd[1,]*bd[2,])
        mem[[idx]]=if(denom>1e-14) min(1,max(0,num/denom)) else 0
      }
      k=setdiff(i,j)
      f(p[k],y[k])-mem[[idx]]*var(y[k])
    })
    c(mean((vals-h)^2),(mean(vals)-h)^2,(max(0,u(p[i],y[i]))-h)^2)
  })
  b=subset(scores,study==e & partition==1 & b==6)
  v=b$loss[match(c('weight_split','weight_averaged','positive'),b$rule)]
  delta=max(abs(rowMeans(z)-v))
  stopifnot(delta<1e-9)
  cat('PASS',e,ncol(z),'six-block choices. Max residual',delta,'\n')
}

# Independently check every patient perturbation and the baseline.
bootstrap=subset(read.csv('cache/study.csv'),role=='boot')
swaps=read.csv('cache/replacement.csv')
ref1=read.csv('results/bootstrap.csv')
ref2=read.csv('results/replacement.csv')
stopifnot(nrow(bootstrap)==100,nrow(swaps)==48,
          all(bootstrap$draw==ref1$replicate+1),all(swaps$position==ref2$position))
recompute=function(d) {
  vapply(seq_len(nrow(d)),function(i){
    gain(as.numeric(d[i,paste0('p',0:3)]),as.numeric(d[i,paste0('y',0:3)]))
  },numeric(1))
}
delta=max(abs(c(recompute(bootstrap)-ref1$direct,recompute(swaps)-ref2$gain)))
stopifnot(delta<1e-11)
cat('PASS baseline and 147 perturbations. Max residual',delta,'\n')
