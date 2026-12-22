suppressPackageStartupMessages({
  library(here)
  library(parallel)
  library(survival)
  library(digest)
})
source(here("R", "core.R"))
source(here("R", "grid.R"))
source(here("R", "summarise_v4.R"))
schema_version <- "5.0"
out_root <- Sys.getenv("OUT_DIR", here("output", "v4"))
chunk_size <- as.integer(Sys.getenv("CHUNK_SIZE", "250"))
budget <- as.numeric(Sys.getenv("BUDGET", "480"))
cores <- as.integer(Sys.getenv("CORES", "4"))
reps_override <- as.integer(Sys.getenv("REPS_OVERRIDE", "0"))
cells_env <- Sys.getenv("CELLS", "")
stage <- Sys.getenv("STAGE", "main")
dir.create(file.path(out_root, "chunks", stage), recursive = TRUE, showWarnings = FALSE)
code_files <- here("R", c("functions.R", "functions2.R", "functions3.R", "core.R", "nb_rule.R", "grid.R", "run_grid.R"))
if (gap_fast_enabled) code_files <- c(code_files,here("R","fast.R"),here("native","gapfast.cpp"),.gaplib)
code_hash <- digest(list(fast=gap_fast_enabled,strict_nb=gap_strict_nb,chunk_size=chunk_size, files=vapply(code_files,function(f) digest(file=f),character(1),USE.NAMES=FALSE)))
grid <- build_grid()
if (reps_override > 0) grid$reps <- pmin(grid$reps, reps_override)
stopifnot(stage %in% c("main","extension"))
if (stage=="extension") {
  chosen <- as.integer(strsplit(cells_env,",",fixed=TRUE)[[1]])
  if (!length(chosen) || anyNA(chosen) || anyDuplicated(chosen) || any(!chosen %in% 1:8)) stop("Provide explicit unique triggered CELLS from 1 to 8")
  grid$reps <- if (reps_override>0) min(reps_override,15000L) else 15000L
  grid$seed <- grid$ext_seed
}
write.csv(grid, file.path(out_root, paste0("scenario_grid_", stage, ".csv")), row.names = FALSE)
cg <- cgd[order(cgd$id, cgd$tstart), ]
pt <- cg[!duplicated(cg$id), c("id", "treat")]
pl <- pt$id[pt$treat == "placebo"]
make_cgd <- function(sel) {
  sub <- cg[cg$id %in% sel, ]
  idx <- match(sub$id, sel)
  ev <- sub$status == 1
  list(x = sample(rep(0:1, length(sel) / 2)), cens = as.numeric(tapply(sub$tstop, idx, max) / 365.25), y = as.numeric(tabulate(idx[ev], length(sel))), id = idx[ev], t = sub$tstop[ev] / 365.25, n = length(sel))
}
gen_for <- function(s) if (s$type == "cgd") function(ss) make_cgd(sample(pl, ss$n)) else sim_data2
cells <- if (nzchar(cells_env)) as.integer(strsplit(cells_env, ",")[[1]]) else grid$cell
manifest_for <- function(s, ch, nrep) list(schema = schema_version, code = code_hash, stage = stage, cell = s$cell, chunk = ch, seed = s$seed,
  spec = digest(s[setdiff(names(s), c("reps"))]), first_rep = (ch - 1) * chunk_size + 1, n_rep = nrep)
jobs <- do.call(rbind, lapply(cells, function(k) data.frame(cell = k, chunk = seq_len(ceiling(grid$reps[k] / chunk_size)))))
jobs$file <- file.path(out_root, "chunks", stage, sprintf("cell_%03d_chunk_%03d.rds", jobs$cell, jobs$chunk))
valid_chunk <- function(f, s, ch, nrep) {
  if (!file.exists(f)) return(FALSE)
  x <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(x)) return(FALSE)
  identical(x$manifest, manifest_for(s, ch, nrep)) && isTRUE(tryCatch(check_chunk_tables(x, (ch - 1) * chunk_size + 1, nrep), error = function(e) FALSE))
}
tmp_left <- list.files(file.path(out_root, "chunks", stage), pattern = "^cell_[0-9]{3}_chunk_[0-9]{3}\\.rds\\.tmp$", full.names = TRUE)
if (length(tmp_left)) file.remove(tmp_left)
existing <- list.files(file.path(out_root, "chunks", stage), full.names = TRUE)
stray <- existing[!grepl("^cell_[0-9]{3}_chunk_[0-9]{3}\\.rds$", basename(existing))]
if (length(stray)) stop("Remove stray or temporary files before running: ", paste(basename(head(stray, 5)), collapse = ", "))
other_code <- vapply(existing, function(f) { x <- tryCatch(readRDS(f), error = function(e) NULL); !is.null(x) && !identical(x$manifest$code, code_hash) }, logical(1))
if (any(other_code)) stop("Chunks from another build are present in this folder. Use a new OUT_DIR for each frozen build.")
nrep_of <- function(k, ch) min(chunk_size, grid$reps[k] - (ch - 1) * chunk_size)
pending <- which(!vapply(seq_len(nrow(jobs)), function(j) valid_chunk(jobs$file[j], as.list(grid[jobs$cell[j], ]), jobs$chunk[j], nrep_of(jobs$cell[j], jobs$chunk[j])), logical(1)))
logf <- file.path(out_root, paste0("chunk_log_", stage, ".csv"))
if (!file.exists(logf)) write("utc_time,cell,chunk,status,seconds,message", logf)
t_start <- Sys.time()
run_chunk <- function(j) {
  if (as.numeric(difftime(Sys.time(), t_start, units = "secs")) > budget) return("skipped")
  k <- jobs$cell[j]; ch <- jobs$chunk[j]
  s <- as.list(grid[k, ]); nrep <- nrep_of(k, ch)
  t0 <- Sys.time()
  res <- tryCatch({
    RNGkind("L'Ecuyer-CMRG")
    set.seed(s$seed)
    st <- .Random.seed
    for (i in seq_len(ch)) st <- nextRNGStream(st)
    gen <- gen_for(s)
    out <- vector("list", nrep)
    sub <- st
    for (i in seq_len(nrep)) {
      ds <- nextRNGSubStream(sub); psd <- nextRNGSubStream(ds); sub <- psd
      out[[i]] <- run_rep4(s, (ch - 1) * chunk_size + i, ds, psd, make_data = gen)
    }
    x <- list(manifest = manifest_for(s, ch, nrep), methods = do.call(rbind, lapply(out, `[[`, "methods")),
      comps = do.call(rbind, lapply(out, `[[`, "comps")), reps = do.call(rbind, lapply(out, `[[`, "reps")))
    tmp <- paste0(jobs$file[j], ".tmp")
    saveRDS(x, tmp)
    if (!file.rename(tmp, jobs$file[j])) stop("rename failed")
    "ok"
  }, error = function(e) paste("error:", gsub(",", ";", conditionMessage(e))))
  write(paste(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), k, ch, if (res == "ok") "ok" else "error", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), if (res == "ok") "" else res, sep = ","), logf, append = TRUE)
  res
}
cat(length(pending), "chunks pending of", nrow(jobs), "\n")
res <- if (length(pending)) mclapply(pending, run_chunk, mc.cores = cores, mc.preschedule = FALSE) else list()
done <- vapply(seq_len(nrow(jobs)), function(j) valid_chunk(jobs$file[j], as.list(grid[jobs$cell[j], ]), jobs$chunk[j], nrep_of(jobs$cell[j], jobs$chunk[j])), logical(1))
bad <- !vapply(res, function(r) is.character(r) && length(r) == 1 && r %in% c("ok", "skipped"), logical(1))
cat(sum(done), "of", nrow(jobs), "chunks valid,", sum(bad), "errors\n")
if (any(bad)) quit(status = 2)
if (!all(done)) quit(status = 3)
