# Base R direct verification of exploratory transfers, shortlist and partial identification.
# Expects read.array and add from the rest of the audit. Excludes all patient identifiers.
check.transfer<-function(){
 n<-5141L
 file<-'replay/pilot_checks.npz'
 z<-read.array(file,'discovery','<f8',n,FALSE)
 v<-read.array(file,'voom','<f8',c(14L,n))
 src<-read.delim('replay/origin.tsv.gz')
 P<-as.matrix(src[,1:14]);Y<-as.matrix(src[,15:28])
 ans<-read.csv("results/shortlist_draws.csv")
 bounds<-read.csv("results/rate_bounds_draws.csv")
 bench<-read.csv("results/comparator_draws.csv")
 series<-c('244679','283313','306437M','306437P','306437A','137430','141571','65832')
 names(series)<-c('primary','primary','mixed','psoriasis','atopic','followup','followup','followup')
 d<-lapply(series,function(key)read.delim(paste0("replay/target",key,".tsv.gz")))
 common<-Reduce(intersect,lapply(d,function(t)t$row))
 stopifnot(length(common)==4218L)
 top<-function(x){
   c0<-sort(x,decreasing=TRUE)[100]
   ifelse(x>c0,1,ifelse(x<c0,0,(100-sum(x>c0))/sum(x==c0)))
 }
 metric<-function(A,U){
   ranks<-apply(A,2,rank,ties.method='average')
   pos<-colSums(U);ok<-pos>0 & pos<nrow(U)
   r<-sapply(which(ok),function(i){
      loc<-U[,i]==0
      (colMeans(ranks[loc,,drop=FALSE])-(sum(loc)+1)/2)/pos[i]
   })
   loss<-if(any(ok))mean(r) else NA_real_
   brier<-mean(sapply(seq_len(ncol(U)),function(i)mean((A-U[,i])^2)))
   c(rankLoss=loss,validRank=sum(ok)*ncol(A),brier=brier)
 }
 compare<-function(obj,w){
    expected<-as.numeric(w[names(obj)])
    stopifnot(identical(is.na(expected),unname(is.na(obj))))
    c((obj-expected)[!is.na(obj)])
 }
 for(m in seq_along(d)){
    key<-series[m];x<-d[[m]];rows<-x$row
    matches<-function(u) u$study==as.integer(substr(key,1,6)) & u$view==names(series)[m]
    id<-as.matrix(x[,-1,drop=FALSE])
    err<-ec<-eb<-numeric()
    M<-ncol(id)/24L
    candidates<-list(discovery=matrix(z[rows],ncol=1),QL=P[rows,],voom=v[rows,])
    weights<-lapply(candidates,function(A)apply(A,2,top))
    for(j in seq_len(24)){
       Z<-id[,(j-1L)*M+seq_len(M),drop=FALSE]
       low<-matrix(0,n,ncol(Z));high<-matrix(1,n,ncol(Z))
       low[rows,]<-high[rows,]<-Z
       b<-c(rateLo=mean(low),rateHi=mean(high),biasLo=mean(P)-mean(high),biasHi=mean(P)-mean(low))
       eb<-c(eb,compare(b,bounds[matches(bounds)&bounds$draw==j,]))
       for(a in names(candidates)){
          A<-candidates[[a]]
          W<-weights[[a]]
          stopifnot(max(abs(colSums(W)-100))<1e-11)
          f<-metric(A,Z)
          if(a=='discovery') f['brier']<-NA_real_
          f<-c(f,expectedCalls=if(a=='discovery')NA_real_ else mean(colSums(W*A)),observedCalls=mean(crossprod(W,Z)))
          ref<-ans[matches(ans)&ans$rule==a&ans$draw==j,]
          stopifnot(nrow(ref)==1L)
          err<-c(err,compare(f,ref))
       }
       for(s in c('native','shared')){
          take<-if(s=='native') rows else common
          u<-Z[match(take,rows),,drop=FALSE]
          leave<-sapply(1:14,function(i)rowMeans(Y[take,-i,drop=FALSE]))
          q<-metric(leave,u)
          h<-metric(matrix(rowMeans(P[take,]),ncol=1),u)
          f<-setNames(c(q[3],q[1],h[3],h[1]),c('empirical','empiricalRank','ensemble','ensembleRank'))
          ec<-c(ec,compare(f,bench[matches(bench)&bench$draw==j&bench$support==s,]))
       }
    }
    add(key,'missing-entry rate bounds',24,eb)
    add(key,'pilot ranking, shortlist and Brier',72,err)
    add(key,'empirical frequency and ensemble',48,ec)
 }
}
check.transfer()
