# Independent base-R audit of Python scores, using elementary pairs.
# Run in the project root. No fitted model or Python module is loaded.
options(digits=16,warn=2)
args <- commandArgs(TRUE)
partial <- '--partial' %in% args
report <- list()
add <- function(group,stat,rows,err){
  if (!length(err)) err <- 0
  if(any(!is.finite(err)) || max(abs(err))>5e-12)stop(group," ",stat," maximum error ",max(abs(err))," with ",rows," rows")
  report[[length(report)+1]] <<- data.frame(group,stat,rows,max_error=max(abs(err)))
}
design <- function(n){
  edge <- combn(n,2)
  four <- combn(n,4)
  six <- combn(n,6)
  membership <- function(X) t(vapply(seq_len(n),function(j)colSums(X==j)>0,logical(ncol(X))))
  U<-membership(edge)
  F<-membership(four)
  S<-membership(six)
  slice <- function(X,cnt) {
    stopifnot(all(colSums(X)==cnt))
    matrix(which(X,arr.ind=TRUE)[,1],nrow=cnt)
  }
  tr<-slice(crossprod(F,S)==4,15)
  # Ordering the six sub-pairs of a quadruple by combn gives complementary pairs in reverse.
  trainpair<-slice(crossprod(U,F)==2,6)
  counterpart<-trainpair[6:1,,drop=FALSE]
  test<-matrix(0L,15,ncol(six))
  for (j in seq_len(ncol(six))){
    a<-S[,j]-F[,tr[,j]]
    test[,j]<-slice(crossprod(U,a)==2,1)
  }
  list(i=edge[1,],j=edge[2,],tt=trainpair,cc=counterpart,train=tr,test=test,
       all=slice(crossprod(U,S)==2,15),hold=slice(crossprod(U,S)==0,choose(n-6,2)),
       other=slice(crossprod(U,U)==0,choose(n-2,2)),left=slice(!S,n-6))
}
at <- function(v,M)matrix(v[M],nrow=nrow(M))
est <- function(p,y,T){
  a<-T$i;b<-T$j
  B<-((p[a]-y[b])^2+(p[b]-y[a])^2)/2
  D<-(y[a]-y[b])^2/2
  U<-B-D
  H<-colMeans(at(U,T$hold))
  d<-at(D,T$tt)
  # Estimate the two competing losses directly on the complementary pairs.
  lraw<-(at(B,T$tt)-at(U,T$cc))^2
  lsub<-(at(U,T$tt)-at(U,T$cc))^2
  w<-as.numeric(colMeans(lraw-lsub)>1e-14)
  den<-colMeans(d*d)
  lambda<-numeric(length(den))
  ok<-den>1e-14
  lambda[ok]<-pmin(1,pmax(0,colMeans(d*(at(B,T$tt)-at(U,T$cc)))[ok]/den[ok]))
  map<-function(v)at(B,T$test)-at(v,T$train)*at(D,T$test)
  raw<-colMeans(at(B,T$all));signed<-colMeans(at(U,T$all))
  H2<-colMeans(at(U,T$other))
  list(C=pmax(signed,0),U=signed,H=H,S=map(w),W=map(lambda),B=raw,
       PV=colMeans(at((p[a]-p[b])^2/2,T$all)),
       k2gain=mean((B-H2)^2-(U-H2)^2),held=at(p,T$left))
}
scores <- function(Z){
  l<-function(q)mean((q-Z$H)^2)
  single<-function(q)l(t(q))
  c(raw=l(Z$B),signed=l(Z$U),positive=l(Z$C),half=l((Z$U+Z$B)/2),zero=l(0),pilotVariance=l(Z$PV),
    weight_split=single(Z$W),weight_averaged=l(colMeans(Z$W)),sign_split=single(Z$S),
    sign_averaged=l(colMeans(Z$S)),delta=single(Z$S)-l(Z$C),allocation=single(Z$S)-l(colMeans(Z$S)),
    gainAvg=l(colMeans(Z$S))-l(Z$C),gainRaw=l(Z$B)-l(Z$C),k2gain=Z$k2gain)
}
T8<-design(8)
studies <- c(177040,137143,193677,141221,116006)
for (g in studies) for(stage in c("main","redraw","influ","finite","precise")){
  if(stage=='precise' && '--pre-precision'%in%args) next
  if (stage %in% c('finite','precise') && !(g %in% c(177040,137143,141221)))next
  name<-paste0(stage,g)
  path<-paste0('results/',name,'.csv')
  if(!file.exists(path)&&partial)next
  v<-read.csv(path,stringsAsFactors=FALSE)
  keep<-v$rows>0
  if (!any(keep)){add(name,'empty list',0,0);next}
  compare <- function(i){
    s<-scores(est(as.numeric(v[i,paste0("p",0:7)]),as.numeric(v[i,paste0("y",0:7)]),T8))
    s-as.numeric(v[i,names(s)])
  }
  dif<-sapply(which(keep),compare)
  add(name,'10 rules and 5 contrasts',sum(keep),dif)
}
if(!partial || file.exists('replay/origin.tsv.gz')){
  T14<-design(14)
  src <-read.delim('replay/origin.tsv.gz')
  stopifnot(nrow(src)==5141L)
  for(key in c('244679','283313','306437M','306437P','306437A','137430','141571','65832')){
    file<-paste0('replay/target',key,'.tsv.gz')
    if(!file.exists(file)&&partial)next
    x<-read.delim(file)
    sub<-substr(key,7,7)
    prefix<-if(key %in% c('137430','141571','65832'))'ad' else if(sub=='')'transport' else 'mixed'
    if (partial && !file.exists(paste0('results/',prefix,'_draws.csv'))) next
    readout<-function(tab){
      z<-read.csv(paste0('results/',prefix,'_',tab,'.csv'),stringsAsFactors=FALSE)
      if(sub=='')return(z[z$study==as.integer(key),])
      z[z$view==c(M='mixed',P='psoriasis',A='atopic')[sub],]
    }
    tab<-readout('draws')
    panel<-readout('panels')
    risk<-readout('risk')
    P<-as.matrix(src[x$row,1:14]);Y<-as.matrix(src[x$row,15:28])
    a<-colMeans(P);b<-colMeans(Y)
    old<-sapply(seq_len(14),function(i)mean(b[-i]))
    ranks<-apply(P,2,rank)
    O<-est(a,b,T14)
    forecast<-function(L){
      nr<-sum(L)
      r<-if(nr>0 && nr<length(L))1-mean((colSums(ranks[L==1,,drop=FALSE])-nr*(nr+1)/2)/(nr*(length(L)-nr))) else NA_real_
      val<-mean((P-L)^2)
      coh<-mean(outer(L,a,'-')^2)
      c(brier=val,constant=coh,gainBrier=coh-val,rankLoss=r,rateMAE=mean(abs(a-mean(L))),
        historyBrier=mean(outer(L,old,'-')^2),historyMAE=mean(abs(old-mean(L))),
        bias=mean(a)-mean(L),meanP=mean(a),meanY=mean(L))
    }
    err<-numeric();other<-numeric();cross<-numeric()
    for(j in seq_len(24)){
      A<-as.matrix(x[,startsWith(colnames(x),paste0('y',j,'_')),drop=FALSE])
      metrics<-apply(A,2,forecast)
      q<-rowMeans(metrics,na.rm=TRUE)
      t0<-as.numeric(tab[tab$draw==j,names(q)])
      t1<-as.matrix(panel[panel$draw==j,names(q)])
      stopifnot(all(is.na(q)==is.na(t0)),all(is.na(t(metrics))==is.na(t1)))
      ok<-sum(is.finite(metrics["rankLoss",]))*ncol(P)
      stopifnot(tab$validRank[tab$draw==j]==ok)
      err<-max(err,abs(q-t0),na.rm=TRUE)
      other<-max(other,abs(t(metrics)-t1),na.rm=TRUE)
      if(ncol(A)>=2){
        test<-rowMeans(combn(seq_len(ncol(A)),2,function(pair){
          colMeans((O$held-mean(A[,pair[1]]))*(O$held-mean(A[,pair[2]])))
        }))
        z<-c(mean_external_reference=mean(test),mean_internal_reference=mean(O$H),
          external_positive=mean((O$C-test)^2),external_sign_split=mean((t(O$S)-test)^2),
          external_sign_averaged=mean((colMeans(O$S)-test)^2),external_raw=mean((O$B-test)^2),
          internal_positive=mean((O$C-O$H)^2),internal_sign_split=mean((t(O$S)-O$H)^2),
          internal_sign_averaged=mean((colMeans(O$S)-O$H)^2),internal_raw=mean((O$B-O$H)^2))
        if (prefix=='ad'){
           u<-unname(z)
           z<-c(external=u[1],internal=u[2],positive=u[3],split=u[4],averaged=u[5],raw=u[6],
                splitGap=u[4]-u[3],averagedGap=u[5]-u[3],rawGap=u[6]-u[3])
        }
        cross<-max(cross,abs(z-as.numeric(risk[risk$study==as.integer(substr(key,1,6)) & risk$draw==j,names(z)])))
      }
    }
    add(key,'forecast draws',nrow(tab),err)
    add(key,'forecast panels',nrow(panel),other)
    if(length(cross))add(key,'risk draws',nrow(risk),cross)
  }
}
source("scripts/forecast_audit.R")
if(!partial)source("scripts/population_audit.R")
if(!partial)source("scripts/yield_audit.R")
if(!partial)source("scripts/finite_audit.R")
if(!partial && !('--pre-precision'%in%args))source("scripts/precision_audit.R")
if(!partial || (file.exists('results/shortlist_draws.csv')&&file.exists('results/rate_bounds_draws.csv')))source('scripts/transfer_audit.R')
if(!partial && !('--core'%in%args)){
  source("scripts/pool_audit.R")
  if('--pre-pool'%in%args)check.panels('swap') else check.panels()
}
out<-do.call(rbind,report)
dir.create("checks",showWarnings=FALSE)
write.csv(out,if(partial)'checks/partial_R.csv' else if('--core'%in%args) 'checks/core_R.csv' else if('--pre-pool'%in%args)'checks/prepool_R.csv' else 'checks/independent_R.csv',row.names=FALSE)
print(out,row.names=FALSE)
cat("PASS independent base-R implementation\n")
