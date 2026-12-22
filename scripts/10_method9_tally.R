root <- here::here("output","production_v7","chunks")
res <- do.call(rbind,lapply(c("main","extension"),function(st) {
  fs <- list.files(file.path(root,st),pattern="\\.rds$",full.names=TRUE)
  do.call(rbind,lapply(fs,function(f){ m <- readRDS(f)$methods; m <- m[m$method==9,]
    k <- as.integer(sub("^cell_(\\d+)_.*","\\1",basename(f)))
    if(!nrow(m)) return(NULL); tb <- table(m$status); data.frame(stage=st,cell=k,status=names(tb),n=as.integer(tb))}))
}))
agg <- aggregate(n~stage+cell+status,res,sum)
write.csv(agg,here::here("output","production_v7","method9_status_by_cell.csv"),row.names=FALSE)
tot <- aggregate(n~stage+status,agg,sum); print(tot)
nonok <- agg[agg$status!="ok",]; w <- aggregate(n~cell,nonok,sum); w <- w[order(-w$n),]; print(head(w,10))
