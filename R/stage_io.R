stage_cells <- function(root, stage) {
  files <- list.files(file.path(root,"chunks",stage))
  if (!length(files)) return(integer())
  stopifnot(all(grepl("^cell_[0-9]{3}_chunk_[0-9]{3}\\.rds$",files)))
  sort(unique(as.integer(substr(files,6,8))))
}
stage_fingerprint <- function(root) {
  f <- file.path(root,"chunks","main","cell_001_chunk_001.rds")
  x <- readRDS(f)
  stopifnot(x$manifest$stage=="main", x$manifest$cell==1, x$manifest$chunk==1,
            nzchar(x$manifest$code), length(x$manifest$code)==1L)
  x$manifest$code
}
cell_data <- function(root,stage,k,code,grid) {
  n <- if(stage=="main") grid$reps[k] else 15000L
  data <- read_stage(root,stage,expected_code=code,only_cell=k)
  stopifnot(all(data$manifest$n_rep==250L),nrow(data$reps)==n,
            setequal(data$reps$rep,seq_len(n)))
  data
}
