# Precision and influence check. Operates on independent randomization draws.
# Use direct allocated products for the covariance. An unordered graph identity
# counts the products of two disjoint edges without storing 128 choose 4 subsets.
precision.stats<-function(row){
   base<-stats.one(row)
   p<-as.double(row[paste0('p',0:7)])
   y<-as.double(row[paste0('y',0:7)])
   z<-est(p,y,T8)
   my<-cbind(positive=z$C,sign_split=colMeans(z$S),sign_averaged=colMeans(z$S),raw=z$B,
             signed=z$U,half=(z$U+z$B)/2,zero=0,pilotVariance=z$PV,
             weight_split=colMeans(z$W),weight_averaged=colMeans(z$W))
   stopifnot(max(abs(base$a-colMeans(my)))<1e-14)
   base$h<-mean(z$H)
   base$joint<-colMeans((z$C-my)*z$H)
   base
}
precision.audit<-function(data){
   n<-nrow(data)
   v<-lapply(seq_len(n),function(k)precision.stats(data[k,]))
   take<-function(f)sapply(v,function(z)z[[f]])
   p<-take('p');y<-take('r');s<-take('v');h<-take('h')
   a<-take('a');b<-take('b');d<-take('dis');joint<-take('joint')
   K<-outer(s,s,'+')/2-outer(p,y)-outer(y,p)+outer(y,y)
   diag(K)<-0
   estimate<-function(id){
       m<-length(id);B<-K[id,id];edges<-B[upper.tri(B)]
       total<-sum(edges);degree<-rowSums(B)
       R<-mean(edges)
       # Subtract ordered pairs that share any vertex. Self-pairs were subtracted twice.
       R2<-(total^2-sum(degree^2)+sum(edges^2))/(choose(m,2)*choose(m-2,2))
       risk.given.omission<-(total-degree)/choose(m-1,2)
       prod.R<-drop(a[,id]%*%risk.given.omission)/m
       mse<-rowMeans(b[,id])-2*prod.R+R2
       dis<-rowMeans(d[,id])
       gap<-mse-mse[1];obs<-dis-dis[1]
       mu<-rowMeans(a[,id]);H<-mean(h[id])
       # Across-assignment mean product, excluding equal indices.
       delta<-sweep(-a[,id],2,a[1,id],'+')
       mat<-sweep(delta%*%(matrix(1,m,m)-diag(m)),2,h[id],'*')
       dh<-rowSums(mat)/(m*(m-1))
       co<-2*(rowMeans(joint[,id])-dh)
       shift<-2*(dh-(prod.R[1]-prod.R))
       stopifnot(max(abs(obs-gap-co-shift))<1e-12)
       cbind(archiveRisk=R,riskSquared=R2,mse=mse,disagreement=dis,
            mseGap=gap,disagreementGap=obs,excessGap=obs-gap,reference=H,
            refMeanError=H-R,directMinusRule=mu[1]-mu,dependence=co,location=shift)
   }
   est0<-estimate(seq_len(n))
   leave<-sapply(seq_len(n),function(i)c(estimate(seq_len(n)[-i])))
   jack<-matrix(sqrt(rowSums((leave-rowMeans(leave))^2)*(n-1)/n),nrow=nrow(est0))
   colnames(jack)<-paste0(colnames(est0),'_jk')
   cbind(est0,jack)
}
precision.check<-function(path='results/precision.csv',stages=c('main','finite','precise')){
   records<-read.csv(path)
   for(id in c(177040,137143,141221))for(stage0 in stages){
     src<-read.csv(sprintf('results/%s%d.csv',stage0,id))
     src<-src[src$alpha==.05 & src$beta==.05,]
     res<-precision.audit(src)
     sel<-records[records$study==id & records$stage==stage0,]
     sel<-sel[match(rownames(res),sel$method),]
     stopifnot(nrow(sel)==10,all(sel$n==nrow(src)))
     sig<-function(d)as.integer(d>1e-14)-as.integer(d< -1e-14)
     stopifnot(all(sig(res[,'mseGap'])==sel$targetSign),all(sig(res[,'disagreementGap'])==sel$observedSign))
     add(paste0(stage0,id),'conditional comparison and reference decomposition',nrow(src),
        res-as.matrix(sel[,colnames(res)]))
   }
   if(length(stages)==3){
     flips<-read.csv('results/precision_flips.csv')
     # pandas writes title-case True/False. Base R can read those tokens as text.
     stopifnot(nrow(flips)==30,!anyDuplicated(flips[c("study","method")]))
     for(nm in c("flip8","flip32","flip128","repeated")){
        v<-as.character(flips[[nm]])
        stopifnot(!anyNA(v),all(toupper(v) %in% c("TRUE","FALSE")))
        flips[[nm]]<-as.logical(v)
     }
     for(i in seq_len(nrow(flips))){
        row<-flips[i,]
        sub<-records[records$study==row$study & records$method==row$method,]
        sub<-sub[match(stages,sub$stage),]
        flip<-sub$observedSign*sub$targetSign<0
        stopifnot(all(flip==c(row$flip8,row$flip32,row$flip128)),
                  row$repeated==(flip[2] && flip[3] && sub$targetSign[2]==sub$targetSign[3]))
     }
   }
}
if(!exists('precision.sandbox'))precision.check()
