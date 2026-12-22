suppressPackageStartupMessages(library(here))
source(here("R","summarise_v4.R"))
source(here("R","decide.R"))
source(here("R","stage_io.R"))
decide_stream <- function(root) {
  g <- build_grid()
  stopifnot(setequal(stage_cells(root,"main"),g$cell))
  code <- stage_fingerprint(root)
  read_m <- function(k,stage) cell_data(root,stage,k,code,g)$methods
  main <- do.call(rbind,lapply(g$cell,function(k) summarise_methods(read_m(k,"main"))))
  ex <- extension_cells(main)
  have <- stage_cells(root,"extension")
  if(length(setdiff(have,ex$cells))) stop("Unexpected extension cell")
  pending <- list(state="pending extension",cells=ex$cells,reasons=ex$reasons,stage1=main,code=code)
  if(length(setdiff(ex$cells,have))) return(pending)
  stage2 <- NULL
  pooled <- main
  if(length(have)) {
    expected <- rule$extension_reps/250
    for(k in have) {
      files <- list.files(file.path(root,"chunks","extension"),pattern=sprintf("^cell_%03d_",k))
      if(length(files)<expected) return(pending)
    }
    all_ext <- lapply(have,function(k){
      m <- read_m(k,"main"); e <- read_m(k,"extension")
      m$stage <- "main"; e$stage <- "extension"
      s2 <- summarise_methods(e)
      e$rep <- e$rep+10000L
      both <- rbind(m,e)
      stopifnot(!anyDuplicated(both[c("cell","rep","method")]))
      p <- summarise_methods(both)
      stopifnot(all(p$reps==25000))
      list(stage2=s2,pooled=p)
    })
    stage2 <- do.call(rbind,lapply(all_ext,`[[`,"stage2"))
    pooled <- rbind(main[!main$cell %in% have,],do.call(rbind,lapply(all_ext,`[[`,"pooled")))
    pooled <- pooled[order(pooled$cell,pooled$method),]
  }
  list(state="final",cells=ex$cells,reasons=ex$reasons,stage1=main,stage2=stage2,
       pooled=pooled,decision=decide_pooled(pooled,g),code=code)
}
if (sys.nframe()==0) {
  root <- Sys.getenv("OUT_DIR",here("output","v4"))
  res <- decide_stream(root)
  saveRDS(res,file.path(root,"decision_stream.rds"))
  cat(res$state,"\nTriggered CELLS=",paste(res$cells,collapse=","),"\n",sep="")
  if (res$state=="final") print(res$decision)
}
