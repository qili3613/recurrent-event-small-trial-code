root <- here::here("output","production_v7","chunks")
out <- list(); i <- 0L
for(st in c("main","extension")) {
  fs <- list.files(file.path(root,st),pattern="\\.rds$",full.names=TRUE)
  for(f in fs) {
    cm <- readRDS(f)$comps; cm <- cm[!duplicated(cm[c("rep","method")]),]
    k <- as.integer(sub("^cell_(\\d+)_.*","\\1",basename(f)))
    tb <- table(cm$method,cm$type)
    i <- i+1L; out[[i]] <- data.frame(stage=st,cell=k,as.data.frame(tb,stringsAsFactors=FALSE))
  }
  write(paste(format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"),paste0("geometry_tally_",st),length(fs),length(fs),sep=","),"progress_log.csv",append=TRUE)
}
x <- do.call(rbind,out); names(x)[3:5] <- c("method","type","n")
x <- aggregate(n~stage+cell+method+type,x,sum)
write.csv(x,here::here("output","production_v7","tables","score_geometry_by_cell.csv"),row.names=FALSE)
cat("done",nrow(x),"\n")
