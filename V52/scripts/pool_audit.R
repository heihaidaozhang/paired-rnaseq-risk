# Independent reconstruction of participant exchanges and complete-panel outcomes.
# Uses base R. read.array() is defined in forecast_audit.R. No Python is called.
check.panels <- function(which=c('swap','pool'),only=NULL) {
  source.data<-as.matrix(read.delim('replay/origin.tsv.gz'))
  meta<-read.csv('results/transfer_summary.csv')
  tol<-1e-14
  zero<-function(x,y){
    stopifnot(length(x)==length(y),all(is.na(x)==is.na(y)))
    (x-y)[is.finite(x)]
  }
  keycols<-function(x)apply(x,2,function(a)paste(sort(a),collapse=","))
  by.panel<-function(P,H,packed,existing=NULL){
    m<-nrow(P)
    # The Brier improvement equals twice the gene-to-outcome covariance
    # minus the within-pilot variance. Use population denominators here.
    pm<-colMeans(P);pbar<-mean(pm)
    var.p<-mean(sweep(P,2,pm)^2)
    h<-vapply(1:14,function(i)mean(H[,-i]),numeric(1))
    avg.p<-rowMeans(P)-pbar
    ranks<-rowMeans(apply(P,2,rank))
    score<-function(y){
       n<-colSums(y); rate<-n/m
       co<-drop(crossprod(avg.p,y))/m
       gain<-2*co-var.p
       constant<-mean(pm^2)+rate*(1-2*pbar)
       brier<-constant-gain
       hist<-mean(h^2)+rate*(1-2*mean(h))
       good<-n>0 & n<m
       loss<-rep(NA_real_,length(n))
       loss[good]<-1-(drop(crossprod(ranks,y))[good]/n[good]-(n[good]+1)/2)/(m-n[good])
       cbind(meanY=rate,brier=brier,constant=constant,historyBrier=hist,rankLoss=loss,
             rateMAE=colMeans(abs(outer(pm,rate,"-"))),bias=pbar-rate,gainBrier=gain,gainHistory=hist-brier)
    }
    scores<-list()
    for(start in seq(1,ncol(packed),by=128)){
       ids<-start:min(ncol(packed),start+127)
       bytes<-as.raw(packed[,ids])
       bits<-matrix(as.integer(rawToBits(bytes)),nrow=8L)[8:1,,drop=FALSE]
       yy<-matrix(bits,ncol=length(ids))
       if(nrow(yy)>m)stopifnot(all(yy[(m+1):nrow(yy),]==0))
       scores[[length(scores)+1]]<-score(yy[1:m,,drop=FALSE])
    }
    if(!is.null(existing))scores[[length(scores)+1]]<-score(existing)
    do.call(rbind,scores)
  }
  gather<-function(S,I) {
    cols<-lapply(seq_len(ncol(S)),function(j) {
      x<-matrix(S[I,j],nrow=nrow(I))
      colMeans(x,na.rm=TRUE)
    })
    out<-do.call(cbind,cols);colnames(out)<-colnames(S)
    out[is.nan(out)]<-NA_real_;out
  }
  panel<-function(key,e,b) {
     flag<-if(e=='306437')substr(key,7,7) else 'A'
     t<-if(e=='306437' && flag!='M')'<i8' else '<i4'
     read.array(paste0('work/design',e,'.npz'),flag,t,c(24,b,12),FALSE)+1L
  }
  if('swap' %in% which)ss<-read.csv('results/swap_draws.csv')
  nameset<-c('244679','283313','306437M','306437P','306437A','137430','141571','65832')
  for(k in seq_along(nameset)){
    key<-nameset[k]
    e<-substr(key,1,6)
    if(!is.null(only) && !(key %in% only))next
    b<-c(2,1,2,1,1,3,2,1)[k]
    view<-c('primary','primary','mixed','psoriasis','atopic',rep('followup',3))[k]
    a<-read.delim(paste0('replay/target',key,'.tsv.gz'))
    P<-source.data[a$row,1:14];H<-source.data[a$row,15:28];m<-nrow(P)
    tags<-panel(key,e,b);init<-matrix(tags[,,1],12,b)
    baseline<-as.matrix(a[,startsWith(names(a),'y1_'),drop=FALSE])
    current<-meta[meta$study==as.integer(e)&meta$view==view,]
    stopifnot(nrow(current)==1L,current$panels==b,ncol(baseline)==b,nrow(baseline)==m)
    if('swap' %in% which){
       # Recreate the complete exchange roster by matching sorted sets in the R task file.
       jobs<-read.table(paste0('ext/swap',e,'.txt'))
       stopifnot(ncol(jobs)==13L,all(jobs[,1]==paste0('Y',0:(nrow(jobs)-1))))
       roster<-keycols(cbind(t(as.matrix(jobs[,-1])),init))
       stopifnot(!anyDuplicated(roster))
       ys<-read.array(paste0('replay/swap',e,'.npz'),'y','|u1',c(nrow(jobs),ceiling(m/8)),FALSE)
       scores<-by.panel(P,H,ys,baseline)
       Ix<-list(match(keycols(init),roster));kind<-'first'
       other<-sort(setdiff(unique(c(tags)),c(init)))
       for(j in seq_len(b))for(u in 1:12)for(v in other) {
         temp<-init;temp[u,j]<-v
         Ix[[length(Ix)+1]]<-match(keycols(temp),roster);kind<-c(kind,'spare')
       }
       if(b>1)for(j in 1:(b-1))for(l in (j+1):b)for(u in 1:12)for(v in 1:12) {
          temp<-init;temp[u,j]<-init[v,l];temp[v,l]<-init[u,j]
          Ix[[length(Ix)+1]]<-match(keycols(temp),roster);kind<-c(kind,'between')
       }
       I<-do.call(cbind,Ix);stopifnot(!anyNA(I))
       tab<-ss[ss$study==as.integer(e)&ss$view==view,]
       stopifnot(ncol(I)==nrow(tab),all(kind==tab$kind),all(tab$change==0:(length(kind)-1)))
       new<-gather(scores,I)
       ok<-colSums(matrix(is.finite(scores[I,'rankLoss']),nrow=b))*14L
       stopifnot(all(ok==tab$validRank))
       add(key,'complete one-exchange assignments',nrow(new),zero(new,as.matrix(tab[,colnames(new)])))
    }
    if(!('pool'%in%which) || k>2)next
    total<-if(b==1)18564L else 1024L
    pack<-read.array(paste0('replay/pools',e,'.npz'),'event','|u1',c(total,ceiling(m/8)),FALSE)
    sc<-by.panel(P,H,pack)
    full.means<-mean(source.data[,1:14])
    upper<-full.means-sc[,'meanY']*m/nrow(source.data)
    sc<-cbind(sc,fullBiasLower=upper-1+m/nrow(source.data),fullBiasUpper=upper)
    est<-gather(sc,matrix(seq_len(total),nrow=b))
    idx<-read.csv('results/pool_decisions.csv')
    v<-idx[idx$study==as.integer(e),]
    t<-read.csv('results/pool_scores.csv');t<-t[t$study==as.integer(e),]
    tail<-read.csv('results/pool_centiles.csv');tail<-tail[tail$study==as.integer(e),]
    d<-est[,'gainBrier'];good<-d>tol;g<-est[,'gainHistory'];z<-est[,'bias']
    stopifnot(v$assignments==length(d),v$favorable==sum(good),v$negative==sum(d< -tol),
      v$atOrBelowFirst==sum(d<=current$gainBrier+tol),v$ties==sum(abs(d)<=tol),
      v$historyWins==sum(g>tol),v$historyLosses==sum(g< -tol),
      v$underestimate==sum(z< -tol),v$overestimate==sum(z>tol),v$invalidRankPanels==sum(is.na(sc[,'rankLoss'])),
      v$underForAllLabels==sum(est[,'fullBiasUpper']< -tol),nrow(t)==ncol(est))
    err<-numeric()
    if(b==2){
       interval<-binom.test(sum(good),length(d))$conf.int
       err<-c(err,interval-c(v$mcLo,v$mcHi))
    }
    for(j in colnames(est)){
       w<-est[,j];w<-w[is.finite(w)]
       r<-t[t$quantity==j,];stopifnot(nrow(r)==1,r$n==length(w))
       out<-quantile(w,c(0,.1,.5,.9,1))
       err<-c(err,out-c(r$minimum,r$p10,r$median,r$p90,r$maximum),mean(w)-r$mean)
       tab<-tail[tail$quantity==j,]
       if(nrow(tab))err<-c(err,quantile(w,tab$percentile/100)-tab$value)
    }
    add(key,'assignment distribution and score summaries',length(d),err)
    if(b==1L){
       # Count adjacent panels by their common eleven participants, with integer bit masks.
       A<-combn(18,12)
       powers<-2^(A-1)
       mask<-colSums(powers)
       root<-sum(2^(init-1))
       pos<-match(root,mask)
       neighbors<-colSums(matrix(A %in% init,12))==11
       face<-matrix(rep(mask,each=12),12)-powers
       nt<-tabulate(face);win<-tabulate(face[,good,drop=FALSE],nbins=length(nt))
       crossing<-sum(win*(nt-win))
       graph<-read.csv('results/pool_graph.csv')
       omit<-sapply(1:18,function(x)mean(good[colSums(A==x)==0]))
       stopifnot(ncol(A)==total,!is.na(pos),all(nt %in% c(0,7)),sum(nt>0)==choose(18,11),
         sum(choose(nt,2))==graph$edges,crossing==graph$crossing,sum(neighbors)==graph$neighbors,
         sum(good[neighbors]!=good[pos])==graph$firstChanges)
       err<-c(d[pos]-current$gainBrier,range(omit)-c(graph$omitMin,graph$omitMax),
          crossing/graph$edges-graph$crossFraction)
       if(any(good))err<-c(err,crossing/(72*sum(good))-graph$lossGivenWin)
       if(any(!good))err<-c(err,crossing/(72*sum(!good))-graph$winGivenLoss)
       add(e,'one-exchange graph',graph$edges,err)
    }
  }
}