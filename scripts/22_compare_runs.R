suppressPackageStartupMessages(library(here))
a <- here("output","production_v6","chunks","main"); b <- here("output","production_v7","chunks","main")
fs <- sort(list.files(a, pattern = "\\.rds$"))
res <- lapply(fs, function(f) {
  x <- readRDS(file.path(a, f)); y <- readRDS(file.path(b, f))
  mx <- x$methods; my <- y$methods
  stopifnot(identical(mx$rep, my$rep), identical(mx$method, my$method))
  o <- mx$method != 9
  cols <- setdiff(names(mx), c())
  same_other <- isTRUE(all.equal(mx[o, ], my[o, ], tolerance = 0, check.attributes = FALSE))
  same_comps <- isTRUE(all.equal(x$comps, y$comps, tolerance = 0, check.attributes = FALSE))
  r9x <- mx[!o, ]; r9y <- my[!o, ]
  data.frame(file = f, cell = as.integer(sub("^cell_(\\d+)_.*", "\\1", f)), same_other = same_other, same_comps = same_comps,
    m9_status_changed = sum(r9x$status != r9y$status), m9_rej_changed = sum((r9x$rej_lo_null | r9x$rej_hi_null) != (r9y$rej_lo_null | r9y$rej_hi_null), na.rm = TRUE),
    m9_ok_v6 = sum(r9x$status == "ok"), m9_ok_v7 = sum(r9y$status == "ok"), n = nrow(r9x))
})
r <- do.call(rbind, res)
write.csv(r, here("output","traceability","run1_vs_run2_chunks.csv"), row.names = FALSE)
cat("chunks compared", nrow(r), " other 18 methods identical in", sum(r$same_other), " score components identical in", sum(r$same_comps), "\n")
s <- aggregate(cbind(m9_status_changed, m9_rej_changed, m9_ok_v6, m9_ok_v7, n) ~ cell, r, sum); print(s)
