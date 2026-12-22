suppressPackageStartupMessages(library(here))
fs <- list.files(here("output","v2","adjusted"), pattern = "^adj_\\d+\\.rds$", full.names = TRUE)
out <- do.call(rbind, lapply(fs, function(f) {
  x <- readRDS(f); m <- x$m; cn <- colnames(m)
  if (is.null(cn)) cn <- rep(c("rlo","rhi","avail","cover","width"), each = ncol(m) / 5)
  k <- ncol(m) / 5
  lab <- as.vector(outer(c("unadjusted","adjusted"), c("Robust Wald z","MD t","Jackknife t","NB Wald"), paste))
  do.call(rbind, lapply(seq_len(k), function(j) {
    g <- function(v) m[, (match(v, c("rlo","rhi","avail","cover","width")) - 1) * k + j]
    data.frame(n = x$s$n, rr = x$s$rr, reps = nrow(m), method = lab[j], rej_two = mean(g("rlo") | g("rhi")), rej_lo = mean(g("rlo")), rej_hi = mean(g("rhi")),
      avail = mean(g("avail")), cover = mean(g("cover")), median_width = median(g("width"), na.rm = TRUE))
  }))
}))
write.csv(out, here("output","production_v7","tables","adjusted_block.csv"), row.names = FALSE)
print(out, digits = 3)
