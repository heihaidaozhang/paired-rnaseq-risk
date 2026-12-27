# Independent arithmetic conditional on the manually curated population review.
local({
path <- if(file.exists('payload/population_review.csv')) 'payload' else 'checks'
read <- function(d,f) read.csv(file.path(d,paste0(f,'.csv')),stringsAsFactors=FALSE,fileEncoding='UTF-8')
pop <- read(path,'population_review')
past <- read(path,'lineage_catalogue')
prior <- pop$series[pop$classification=='overlap']
ex <- pop$series[pop$classification=='external']
stopifnot(length(ex)==10, nrow(past)==321, sum(past$inFirstInventory)==277,
         length(prior)==1, prior=='GSE65832', 'GSE58558'%in%past$series,
         pop$linkedSeries[pop$series==prior]=='GSE58558',
         !any(ex%in%past$series),!anyDuplicated(pop$series))
p <- read('results','participation')
u <- paste0('GSE',p$study)%in%ex
tab <- read('results','population_totals')
diff <- c()
for(i in seq_len(nrow(tab))){
 r <- tab[i,]
 a <- p$role==r$role | r$role=='all'
 g <- p[a&u,]
 chk <- c(sum(a),nrow(g),sum(p$pairs[a]),sum(g$pairs),sum(g$firstDistinct),sum(g$mainDistinct),sum(g$lockedWithSensitivity))
 diff <- c(diff,abs(chk-as.numeric(r[,-1])))
}
add("all", "external denominators", nrow(tab),diff)
d <- read('results','decisions')
large <- read('results','primary')
t <- read('results','transfer_summary')
ps <- subset(t,section=='transport')
ad <- subset(t,section=='ad')
key <- list(large,ps,ad)
valid <- list(large$eligible==8,ps$coverage>=.5,ad$coverage>=.5)
sign <- list(large$mean>1e-14,ps$gainBrier>1e-14,ad$bias>1e-14)
qual <- lapply(key,function(z)paste0('GSE',z$study)%in%ex)
pool <- function(z)as.logical(tapply(z,ad$study==65832,all))
valid[[4]] <- pool(valid[[3]])
sign[[4]] <- pool(sign[[3]])
qual[[4]] <- pool(qual[[3]])
stopifnot(identical(d$question,c('large_archive','transport','followup_atopic','followup_by_depositor')))
flag <- function(s)as.integer(toupper(as.character(s))=='TRUE')
diff <- c()
for(i in 1:4){
 r <- d[i,]
 v <- valid[[i]]
 f <- v & sign[[i]]
 e <- qual[[i]]
 chk <- c(length(v),sum(v),sum(f),all(f),sum(e),sum(e&f),all(e&f))
 diff <- c(diff,abs(chk-c(r$total,r$evaluable,r$favorable,flag(r$numericalPass),r$eligibleExternal,r$externalFavorable,flag(r$met))))
}
add('all','numerical and external decisions',4,diff)
})
