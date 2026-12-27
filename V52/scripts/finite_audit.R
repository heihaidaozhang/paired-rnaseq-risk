# Additional base-R audit called from verify.R. Sum over unordered subsets and
# symmetrize. Unlike the analysis code this uses no total-minus-overlap shortcut.
stats.one <- function(row) {
  p <- as.double(row[paste0("p",0:7)])
  y <- as.double(row[paste0("y",0:7)])
  o <- est(p,y,T8)
  g <- list(positive=o$C,sign_split=o$S,sign_averaged=colMeans(o$S),raw=o$B,
            signed=o$U,half=(o$B+o$U)/2,zero=o$C*0,pilotVariance=o$PV,
            weight_split=o$W,weight_averaged=colMeans(o$W))
  loss <- function(v) mean((if(is.null(dim(v))) v-o$H else t(v)-o$H)^2)
  list(p=mean(p),r=mean(y),v=mean(p^2),
       a=sapply(g,mean),b=sapply(g,function(x)mean(x*x)),dis=sapply(g,loss))
}
# Each row of z depends only on one pair, triple or quadruple of partitions.
# Compute full and leave-one-out means by dropping every affected subset.
deletions <- function(z,sets,n){
  if(is.null(dim(z)))z<-matrix(z,ncol=1L)
  vals<-lapply(seq_len(n),function(j) colMeans(z[colSums(sets==j)==0,,drop=FALSE]))
  rbind(colMeans(z),do.call(rbind,vals))
}
archive.audit <- function(x) {
  n <- nrow(x)
  v <- lapply(seq_len(n),function(i)stats.one(x[i,]))
  a <- t(sapply(v,function(o)o$a))
  m <- colnames(a)
  p <- sapply(v,function(o)o$p)
  r <- sapply(v,function(o)o$r)
  s <- sapply(v,function(o)o$v)
  h <- function(i,j)(s[i]+s[j])/2-p[i]*r[j]-p[j]*r[i]+r[i]*r[j]
  p2<-combn(n,2);p3<-combn(n,3);p4<-combn(n,4)
  R<-deletions(h(p2[1,],p2[2,]),p2,n)[,1]
  cross<-function(i,j,k) a[i,,drop=FALSE]*h(j,k)
  i<-p3[1,];j<-p3[2,];k<-p3[3,]
  mr<-deletions((cross(i,j,k)+cross(j,k,i)+cross(k,i,j))/3,p3,n)
  i<-p4[1,];j<-p4[2,];k<-p4[3,];l<-p4[4,]
  rsq<-deletions((h(i,j)*h(k,l)+h(i,k)*h(j,l)+h(i,l)*h(j,k))/3,p4,n)[,1]
  vals<-function(f)deletions(t(sapply(v,function(o)o[[f]])),matrix(seq_len(n),nrow=1),n)
  mse<-vals('b')-2*mr+rsq;dis<-vals('dis')
  z1<-mse-mse[,'positive'];z2<-dis-dis[,'positive']
  same<-function(vec)matrix(vec,nrow=n+1,ncol=length(m))
  z<-list(archiveRisk=same(R),riskSquared=same(rsq),mse=mse,disagreement=dis,
          mseGap=z1,disagreementGap=z2,excessGap=z2-z1)
  jk<-function(b)apply(b[-1,,drop=FALSE],2,sd)*(n-1)/sqrt(n)
  std<-sapply(z,jk);colnames(std)<-paste0(colnames(std),'_jk')
  out<-cbind(sapply(z,function(b)b[1,]),std)
  rownames(out)<-m
  out
}
expect<-read.csv("results/archive_estimates.csv")
for(id in c(177040,137143,141221))for(stage0 in c('main','finite')){
  v<-read.csv(sprintf('results/%s%d.csv',stage0,id))
  v<-v[v$alpha==.05 & v$beta==.05,]
  res<-archive.audit(v)
  tab<-expect[expect$stage==stage0 & expect$study==id,]
  table0<-as.matrix(tab[match(rownames(res),tab$method),colnames(res)])
  add(paste0(stage0,id),'conditional MSE and MC jackknife',nrow(v),res-table0)
}
