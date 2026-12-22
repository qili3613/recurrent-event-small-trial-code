suppressPackageStartupMessages({library(here); library(survival)})
Sys.setenv(GAP_FAST = "1")
source(here("R", "core.R"))
cg <- cgd[order(cgd$id, cgd$tstart), ]
ids <- unique(cg$id); pt <- cg[!duplicated(cg$id), c("id", "treat")]
make_d <- function(sel) {
  sub <- cg[cg$id %in% sel, ]; idx <- match(sub$id, sel); ev <- sub$status == 1
  list(x = as.numeric(tapply(sub$treat == "rIFN-g", idx, any)), cens = as.numeric(tapply(sub$tstop, idx, max) / 365.25),
       y = as.numeric(tabulate(idx[ev], length(sel))), id = idx[ev], t = sub$tstop[ev] / 365.25, n = length(sel))
}
set.seed(20261222)
sel <- c(sample(pt$id[pt$treat == "placebo"], 15), sample(pt$id[pt$treat == "rIFN-g"], 15))
out <- do.call(rbind, lapply(list(full = make_d(ids), subsample = make_d(sel)), function(d) {
  ov <- sapply(seq_along(d$t), function(j) { i <- d$id[j]; other <- d$x != d$x[i]; any(other & d$cens >= d$t[j]) })
  do.call(rbind, lapply(0:1, function(g) {
    ev <- d$x[d$id] == g
    yo <- tabulate(d$id[ev & ov], d$n)[d$x == g]
    data.frame(arm = c("placebo", "interferon gamma")[g + 1], patients = sum(d$x == g), events = sum(d$y[d$x == g]),
      patients_with_events = sum(d$y[d$x == g] > 0), overlapping_events = sum(yo), patients_with_overlapping_events = sum(yo > 0),
      squared_tail_limit = if (sum(yo) > 0) sum(yo)^2 / sum(yo^2) else NA)
  }))
}))
out$data <- rep(c("full trial", "subsample of 30"), each = 2)
print(out)
write.csv(out, here("output", "traceability", "cgd_arm_counts.csv"), row.names = FALSE)
