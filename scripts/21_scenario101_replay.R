suppressPackageStartupMessages({library(here); library(parallel)})
source(here("R","core.R")); source(here("R","grid.R"))
g <- build_grid(); s <- as.list(g[g$cell == 101, ])
f <- here("output","production_v7","chunks","main","cell_101_chunk_013.rds")
if (!file.exists(f)) f <- list.files(here("output","production_v7","chunks","main"), pattern = "^cell_101_", full.names = TRUE)[13]
x <- readRDS(f)
RNGkind("L'Ecuyer-CMRG")
reps <- x$reps
out <- mclapply(seq_len(nrow(reps)), function(i) {
  ds <- as.integer(strsplit(reps$seed[i], " ")[[1]]); psd <- nextRNGSubStream(ds)
  r <- run_rep4(s, reps$rep[i], ds, psd)
  m <- r$methods[r$methods$method == 11, ]
  c(lo = m$rej_lo_null, hi = m$rej_hi_null)
}, mc.cores = 4)
o <- do.call(rbind, out)
st <- x$methods[x$methods$method == 11, ]
cat(basename(f), "replicates", nrow(o), " stored rejections", sum(st$rej_lo_null | st$rej_hi_null), " replayed", sum(o[, 1] | o[, 2]),
    " identical decisions", all(o[, 1] == st$rej_lo_null & o[, 2] == st$rej_hi_null), "\n")
