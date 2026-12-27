# Optional base-R calculation for the already fixed development coefficients.
# No fitting, target-study files, individual identifiers or external packages.
# Arguments are the development payload directory, certificate CSV and output CSV.
args<-commandArgs(trailingOnly=TRUE)
defaults<-c("payload","checks/development_certificate.csv","checks/development_numerical.csv")
if(length(args)) defaults[seq_along(args)]<-args
stopifnot(length(defaults)==3L)
file<-function(x)file.path(defaults[1L],paste0("development_",x))
index<-read.csv(file("index.csv"))
cert<-read.csv(defaults[2L])
get.array<-local({
  studies<-integer(0)
  source("scripts/forecast_audit.R",local=TRUE)
  read.array
})
n<-sum(index$sampled)
z<-as.vector(get.array(file("scores.npz"),"z","<f8",n,unit=FALSE))
y<-as.vector(get.array(file("scores.npz"),"y","|u1",n))
stopifnot(nrow(cert)==1, nrow(index)==348, n==550561, length(unique(index$study))==15,
  all(index$first+index$sampled==cumsum(index$sampled)),
  all(index$sampled==pmin(index$genes,1600)),all(index$genes>=200),
  all(abs(z)<=12),all(y==0|y==1),sum(index$archivedHits!=index$rebuiltHits)==cert$hitTotalMismatches)
idx<-rep(seq_len(nrow(index)),index$sampled)
stopifnot(all(rowsum(y,idx,reorder=FALSE)==index$sampledHits))
# Build normalized weights from the study frequencies, independently of the CSV weights.
m<-ave(index$split,index$study,FUN=length)
w<-1/(15*m[idx]*index$sampled[idx])
# Fixed balanced reduction works even when R accumulates in binary64.
# The original weights and tolerances apply. Zero padding leaves the sum unchanged.
paired_sum<-function(x){
  stopifnot(is.numeric(x),length(x)>0L,all(is.finite(x)))
  x<-as.vector(x)
  while(length(x)>1L){
    if(length(x)%%2L)x<-c(x,0)
    j<-seq_len(length(x)%/%2L)
    x<-x[j]+x[length(j)+j]
  }
  x[[1L]]
}
stopifnot(abs(paired_sum(w)-1)<1e-14,max(abs(tapply(w,index$study[idx],paired_sum)-1/15))<1e-14)
avg<-function(x)paired_sum(w*x)
a<- -2.9197880475487454
b<-  0.7340060990725358
lambda<-0.0005
eta<-a+b*z
p<-plogis(eta)
ga<-avg(p-y)
gb<-avg(z*(p-y))+2*lambda*b
q<-p-ga
stopifnot(min(q)>0,max(q)<1,abs(avg(q-y))<1e-14)
objective<-avg(pmax(eta,0)+log1p(exp(-abs(eta)))-y*eta)+lambda*b*b
dual<- -avg(q*log(q)+(1-q)*log1p(-q))-avg(z*(q-y))^2/(4*lambda)
D<-avg(q*log1p(-ga/p)+(1-q)*log1p(ga/(1-p)))
klGap<-D+(gb-ga*avg(z))^2/(4*lambda)
tol<-5e-14
stopifnot(ga>=cert$gradInterceptLower-tol,ga<=cert$gradInterceptUpper+tol,
  gb>=cert$gradSlopeLower-tol,gb<=cert$gradSlopeUpper+tol,
  min(p,1-p)>=cert$marginLower-tol,
  avg(1/(p*(1-p)))<=cert$weightedReciprocalUpper+tol,
  abs(gb-ga*avg(z))<=cert$adjustedSlopeMagnitudeUpper+tol,
  abs(objective-dual-klGap)<tol,objective-dual>=-tol,klGap>=-tol,
  klGap<=cert$objectiveGapUpper+tol,
  (sqrt(ga^2+gb^2)<1e-5)==as.logical(cert$insideHistoricalCheck))
A<-cbind(1,z)
H<-crossprod(A,A*as.vector(w*p*(1-p)))+diag(c(0,2*lambda))
g<-c(ga,gb)
Inv<-solve(H)
rho<-sqrt(drop(t(g)%*%Inv%*%g))
e<-cbind(1,c(-12,12))
kappa<-sqrt(max(diag(e%*%Inv%*%t(e))))
shift<-if(4*rho*kappa<1)rho*kappa/2 else 1
stopifnot(max(abs(c(H[1,1]-cert$hessian00,H[1,2]-cert$hessian01,H[2,2]-cert$hessian11)))<1e-10,
    det(H)>=cert$hessianDetLower-1e-11,
    rho<=cert$inverseNormGradientUpper+1e-12,kappa<=cert$inverseNormDesignUpper+1e-8,
    shift<=cert$probabilityShiftUpper+1e-11,min(2,4*shift)<=cert$brierGainShiftUpper+5e-11,
    !as.logical(cert$localCondition)||4*rho*kappa<1)
audit<-data.frame(recoveredOccurrences=n,weightedRate=avg(y),weightedForecast=avg(p),
  gradIntercept=ga,gradSlope=gb,gradientNorm=sqrt(ga^2+gb^2),lossValue=objective,
  feasibleDual=dual,directGap=objective-dual,divergenceGap=klGap,roundingAllowance=tol,
  computedGradientMetric=rho,computedDesignMetric=kappa,computedProbabilityLimit=shift)
options(digits=16)
print(audit)
write.csv(audit,defaults[3L],row.names=FALSE,quote=FALSE)
