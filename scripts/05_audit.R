suppressPackageStartupMessages(library(here))
source(here("R","audit_stream.R"))
root <- Sys.getenv("OUT_DIR"); stage <- Sys.getenv("STAGE","main"); cores <- as.integer(Sys.getenv("CORES","4")); fast <- Sys.getenv("MASK_FAST","0")=="1"
only <- Sys.getenv("ONLY_CELLS","")
beat <- function(step,done,total) write(paste(format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"),step,done,total,sep=","),here("output","production_v7","audit_progress.csv"),append=TRUE)
g <- build_grid()
code <- stage_fingerprint(root)
cells <- stage_cells(root,stage)
if(stage=="main") {
  fn <- here("output","v4","audit_indices_frozen.csv")
  stopifnot(setequal(cells,g$cell),unname(tools::md5sum(fn))=="6a9626d2a57517ad7238d81e46964aa9")
  plan <- read.csv(fn)
  stopifnot(setequal(plan$cell,g$cell[g$changing_risk]),nrow(plan)==4600L)
} else {
  decision <- readRDS(file.path(root,"decision_stream.rds"))
  fn <- here("output","v4","extension_candidates.csv")
  stopifnot(identical(decision$code,code),setequal(cells,decision$cells),all(cells %in% 1:8),unname(tools::md5sum(fn))=="d50bb2f3b7ab9b3ef8f7594afad36fba")
  plan <- read.csv(fn); plan <- plan[plan$cell %in% cells,]
  stopifnot(setequal(cells,plan$cell))
}
stopifnot(!anyDuplicated(plan),all(table(plan$cell)==25L))
if(nzchar(only)) cells <- intersect(cells,as.integer(strsplit(only,",")[[1]]))
part <- file.path(root,paste0("audit_",stage,"_parts")); dir.create(part,showWarnings=FALSE)
tot <- length(cells); i <- 0L
for(k in cells) {
  f <- file.path(part,sprintf("cell_%03d.rds",k))
  i <- i+1L
  if(file.exists(f)) next
  t0 <- Sys.time()
  st <- cell_data(root,stage,k,code,g)
  r <- audit_cell(st,k,plan,stage,g,cores,fast)
  saveRDS(r,f)
  beat(paste0("audit_",stage,"_cell_",k,"_",round(as.numeric(difftime(Sys.time(),t0,units="secs"))),"s"),i,tot)
}
if(!nzchar(only)) {
  result <- do.call(rbind,lapply(cells,function(k) readRDS(file.path(part,sprintf("cell_%03d.rds",k)))))
  stopifnot(sum(result$sample=="random")==2*nrow(plan))
  write.csv(result,file.path(root,paste0("audit_",stage,".csv")),row.names=FALSE)
  print(table(result$sample,result$ok))
  if(!all(result$ok)) cat("Audit discrepancies require diagnosis before reporting\n")
}
