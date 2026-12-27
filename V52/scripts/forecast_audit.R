# Read the two contiguous NPY arrays in each replay/forecasts*.npz without
# using Python or external R packages. The analysis exports little-endian values.
read.array<-function(path,name,type,shape,unit=TRUE){
  z<-unz(path,paste0(name,".npy"),open="rb")
  on.exit(close(z))
  bytes<-function(n)readBin(z,"integer",size=1L,n=n,signed=FALSE)
  stopifnot(identical(bytes(8L),as.integer(c(147,78,85,77,80,89,1,0))))
  len<-readBin(z,'integer',size=2,n=1,signed=FALSE,endian='little')
  hdr<-rawToChar(as.raw(bytes(len)))
  stopifnot(grepl("'fortran_order': False",hdr,fixed=TRUE),
            grepl(paste0("'descr': '",type,"'"),hdr,fixed=TRUE),
            grepl(paste0("'shape': (",paste(shape,collapse=", "),if(length(shape)==1) ",)" else ")"),hdr,fixed=TRUE))
  n<-prod(shape)
  if(type=='<f8') x<-readBin(z,'double',size=8,n=n,endian='little') else if(type %in% c('<i4','<i8')){
     width<-as.integer(substr(type,3,3))
     b<-matrix(bytes(width*n),nrow=width)
     stopifnot(ncol(b)==n,all(b[-1,,drop=FALSE]==0))
     x<-b[1,]
  } else {
     stopifnot(type=='|u1')
     x<-bytes(n)
  }
  stopifnot(length(x)==n,all(is.finite(x)),!unit || all(x>=0 & x<=1))
  array(x,rev(shape))
}
for (g in studies){
  v<-read.csv(sprintf('results/forecasts%d.csv',g))
  if(nrow(v)==0)next
  G<-v$rows[1]
  path<-sprintf('replay/forecasts%d.npz',g)
  p<-read.array(path,'p','<f8',c(8,2,8,G))
  labels<-read.array(path,'y','|u1',c(8,8,G))
  dif<-list()
  for (r in seq_len(nrow(v))){
     d<-v$draw[r]
     s<-match(v$rule[r],c('CalQL','voom'))
     sums<-list()
     for(i in 1:8){
        q<-p[,i,s,d]
        P0<-mean(q)
        rk<-rank(q)
        for(j in setdiff(1:8,i)){
           z<-labels[,j,d];count<-sum(z)
           rankLoss<-if(count==0||count==G)NA_real_ else 1-(mean(rk[z==1])-(count+1)/2)/(G-count)
           sums[[length(sums)+1]]<-c(brier=mean((z-q)^2),constant=mean((z-P0)^2),
             rankLoss=rankLoss,rateMAE=abs(mean(z)-P0),meanP=P0,meanY=mean(z),bias=P0-mean(z))
        }
     }
     y<-do.call(rbind,sums)
     stopifnot(nrow(y)==56,v$validRank[r]==sum(!is.na(y[,'rankLoss'])))
     avg<-colMeans(y,na.rm=TRUE)
     dif[[r]]<-as.numeric(v[r,names(avg)])-avg
  }
  add(g,'forecast Brier, rate, rank by partition and rule',length(dif),unlist(dif))
}
