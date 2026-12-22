suppressPackageStartupMessages(library(here))
source(here("R", "core.R"))
source(here("R", "grid.R"))
read_stage <- function(out_root, stage, expected_code = NULL, only_cell = NULL) {
  fs <- list.files(file.path(out_root, "chunks", stage), pattern = "^cell_[0-9]{3}_chunk_[0-9]{3}\\.rds$", full.names = TRUE)
  stray <- setdiff(list.files(file.path(out_root, "chunks", stage)), basename(fs))
  if (length(stray)) stop("Unexpected files in chunk folder: ", paste(head(stray, 5), collapse = ", "))
  if (!is.null(only_cell)) fs <- fs[startsWith(basename(fs),sprintf("cell_%03d_",only_cell))]
  stopifnot(length(fs)>0)
  xs <- lapply(fs, readRDS)
  man <- do.call(rbind, lapply(xs, function(x) data.frame(cell = x$manifest$cell, chunk = x$manifest$chunk, stage = x$manifest$stage,
    code = x$manifest$code, first_rep = x$manifest$first_rep, n_rep = x$manifest$n_rep)))
  stopifnot(all(man$stage == stage), length(unique(man$code)) == 1, !anyDuplicated(man[c("cell", "chunk")]))
  if (!is.null(expected_code)) stopifnot(all(man$code == expected_code))
  stopifnot(identical(basename(fs), sprintf("cell_%03d_chunk_%03d.rds", man$cell, man$chunk)))
  for (j in seq_along(xs)) check_chunk_tables(xs[[j]], man$first_rep[j], man$n_rep[j])
  if (!is.null(only_cell)) {
    gg <- build_grid()
    if (stage=="extension") gg$seed <- gg$ext_seed
    ss <- as.list(gg[only_cell,])
    spec <- digest::digest(ss[setdiff(names(ss),"reps")])
    stopifnot(all(man$cell==only_cell), all(man$chunk==seq_len(nrow(man))),
              all(man$first_rep==cumsum(man$n_rep)-man$n_rep+1))
    for(x in xs) stopifnot(identical(x$manifest$schema,"5.0"),
                          x$manifest$seed==ss$seed,identical(x$manifest$spec,spec))
  }
  out <- list(methods = do.call(rbind, Map(function(x, k) cbind(cell = k, x$methods), xs, man$cell)),
    comps = do.call(rbind, Map(function(x, k) cbind(cell = k, x$comps), xs, man$cell)),
    reps = do.call(rbind, Map(function(x, k) cbind(cell = k, x$reps), xs, man$cell)), manifest = man)
  stopifnot(!anyDuplicated(out$methods[c("cell", "rep", "method")]), !anyDuplicated(out$reps[c("cell", "rep")]),
    !anyDuplicated(out$comps[c("cell", "rep", "method", "comp")]))
  out
}
check_chunk_tables <- function(x, first_rep, n_rep) {
  reps <- seq(first_rep, length.out = n_rep)
  stopifnot(nrow(x$reps) == n_rep, setequal(x$reps$rep, reps), !anyDuplicated(x$reps$rep),
    nrow(x$methods) == 19 * n_rep, !anyDuplicated(x$methods[c("rep", "method")]), setequal(x$methods$rep, reps), all(x$methods$method %in% 1:19))
  cm <- x$comps
  stopifnot(all(cm$method %in% c(6, 17)), setequal(cm$rep, reps))
  for (m in c(6, 17)) {
    a <- cm[cm$method == m, ]
    stopifnot(setequal(a$rep, reps))
    per <- split(a, a$rep)
    for (p in per) {
      if (nrow(p) == 1 && is.na(p$comp[1])) { stopifnot(p$status[1] != "constructed" || p$type[1] %in% c("empty", "empty with undefined point")); next }
      stopifnot(p$status[1] == "constructed", identical(as.integer(p$comp), seq_len(nrow(p))), all(p$ncomp == nrow(p)),
        all(p$lower <= p$upper), nrow(p) == 1 || all(head(p$upper, -1) <= tail(p$lower, -1)))
    }
  }
  invisible(TRUE)
}
summarise_methods <- function(m) {
  m$rej2 <- as.integer(m$rej_lo_null == 1 | m$rej_hi_null == 1)
  m$rej_t2 <- ifelse(is.na(m$avail_target2), NA_real_, ifelse(m$avail_target2 == 1, m$rej_target2, 0))
  key <- interaction(m$cell, m$method, drop = TRUE)
  agg <- function(v) tapply(v, key, mean)
  R <- tapply(m$rep, key, length)
  ids <- do.call(rbind, strsplit(names(R), ".", fixed = TRUE))
  out <- data.frame(cell = as.integer(ids[, 1]), method = as.integer(ids[, 2]), reps = as.integer(R),
    avail_null = agg(m$avail_null), rej_two = agg(m$rej2), rej_lo = agg(m$rej_lo_null), rej_hi = agg(m$rej_hi_null),
    rej_two_given_avail = tapply(m$rej2[m$avail_null %in% 1], key[m$avail_null %in% 1], mean)[names(R)],
    avail_truth = agg(m$avail_truth), cover = agg(m$cover_truth),
    cover_given_avail = tapply(m$cover_truth[m$avail_truth %in% 1], key[m$avail_truth %in% 1], mean)[names(R)],
    single_bounded = agg(m$single_bounded), avail_target2 = agg(m$avail_target2), rej_target2 = agg(m$rej_t2),
    median_width = tapply(m$width, key, median, na.rm = TRUE), row.names = NULL)
  out$mcse_rej_two <- sqrt(out$rej_two * (1 - out$rej_two) / out$reps)
  test_only <- out$method %in% c(8, 11)
  out[test_only, c("avail_truth", "cover", "cover_given_avail", "single_bounded", "median_width")] <- NA
  g <- build_grid()
  gi <- match(out$cell, g$cell)
  unknown <- (out$method %in% c(7, 8, 9, 18) & !g$nb_target_known[gi]) | (out$method == 10 & !g$crude_target_known[gi])
  out[unknown, c("avail_target2", "rej_target2")] <- NA
  out[order(out$cell, out$method), ]
}
summarise_sets <- function(cm) {
  first <- cm[!duplicated(cm[, c("cell", "rep", "method")]), ]
  as.data.frame.matrix(table(paste(first$cell, first$method), first$type))
}
paired_diff <- function(m, cell, a, b, joint = FALSE) {
  m$rej2 <- as.integer(m$rej_lo_null == 1 | m$rej_hi_null == 1)
  key <- if ("stage" %in% names(m)) c("stage", "rep") else "rep"
  x <- m[m$cell == cell & m$method == a, c(key, "rej2", "avail_null")]; y <- m[m$cell == cell & m$method == b, c(key, "rej2", "avail_null")]
  stopifnot(nrow(x) > 0, !anyDuplicated(x[key]), !anyDuplicated(y[key]), nrow(x) == nrow(y))
  z <- merge(x, y, by = key)
  stopifnot(nrow(z) == nrow(x))
  if (joint) z <- z[z$avail_null.x == 1 & z$avail_null.y == 1, ]
  dd <- z$rej2.x - z$rej2.y
  c(diff = if (length(dd)) mean(dd) else NA_real_, se = if (length(dd) > 1) sd(dd) / sqrt(length(dd)) else NA_real_, n = length(dd))
}
