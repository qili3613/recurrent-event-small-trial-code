suppressPackageStartupMessages(library(here))
source(here("R","grid.R")); g <- build_grid()
pc <- g$cell[g$rr != 1]
out <- do.call(rbind, lapply(pc, function(k) {
  fs <- list.files(here("output","production_v7","chunks","main"), pattern = sprintf("^cell_%03d_", k), full.names = TRUE)
  m <- do.call(rbind, lapply(fs, function(f) { x <- readRDS(f)$methods; x[x$method %in% c(5, 6, 11), c("rep", "method", "rej_lo_null", "rej_hi_null", "avail_null")] }))
  w <- reshape(transform(m, rj = as.integer(rej_lo_null | rej_hi_null))[c("rep", "method", "rj", "avail_null")], idvar = "rep", timevar = "method", direction = "wide")
  pr <- list(c(5, 6), c(5, 11), c(11, 6))
  do.call(rbind, lapply(pr, function(p) {
    a <- w[[paste0("rj.", p[1])]]; b <- w[[paste0("rj.", p[2])]]
    both <- w[[paste0("avail_null.", p[1])]] == 1 & w[[paste0("avail_null.", p[2])]] == 1
    d <- a - b; d2 <- d[both]
    data.frame(cell = k, n = g$n[g$cell == k], mu = g$mu[g$cell == k], rr = g$rr[g$cell == k], block = g$block[g$cell == k], pair = paste(p, collapse = " minus "),
      reps = length(d), diff = mean(d), se = sd(d) / sqrt(length(d)), diff_joint = mean(d2), se_joint = sd(d2) / sqrt(length(d2)))
  }))
}))
write.csv(out, here("output","production_v7","tables","paired_power_differences.csv"), row.names = FALSE)
print(out[out$block == "power" & out$mu == 8 & out$rr == 0.5 & out$n %in% c(20, 40, 100), c("n", "pair", "diff", "se")], digits = 2)
