suppressPackageStartupMessages(library(here))
source(here("R", "functions2.R"))
U_only <- function(d, b) {
  o <- order(d$t); te <- d$t[o]; xe <- d$x[d$id[o]]
  c0 <- sort(d$cens[d$x == 0]); c1 <- sort(d$cens[d$x == 1])
  r0 <- length(c0) - findInterval(te, c0, left.open = TRUE)
  r1 <- length(c1) - findInterval(te, c1, left.open = TRUE)
  sapply(b, function(bb) sum(xe - r1 * exp(bb) / (r0 + r1 * exp(bb))))
}
true_effect <- function(s, n_big = 1e5, seed = 1) {
  set.seed(seed)
  s$n <- n_big
  d <- sim_data2(s)
  b <- uniroot(function(bb) U_only(d, bb), c(-5, 5), tol = 1e-10)$root
  s0 <- s; s0$drop1 <- 0; s0$drop0 <- 0; s0$death <- 0; s0$entry <- "none"
  d0 <- sim_data2(s0)
  c(lwyy_limit = exp(b), count_ratio_full_followup = mean(d0$y[d0$x == 1]) / mean(d0$y[d0$x == 0]),
    count_ratio_observed = (sum(d$y[d$x == 1]) / sum(d$cens[d$x == 1])) / (sum(d$y[d$x == 0]) / sum(d$cens[d$x == 0])))
}
base <- list(n = 20, ptrt = 0.5, mu = 8, shape = 1.5, frailty = "gamma", nu1 = 1.5, nu0 = 1.5, rr = 0.5, drop1 = 0.3, drop0 = 0.3, droptype = "uniform", entry = "none", death = 0, kappa = 0, delta = 0)
mk <- function(...) { s <- base; a <- list(...); s[names(a)] <- a; s }
sc <- list(
  "check: core rate ratio 0.5" = mk(),
  "event dependence (intensity doubled after first event)" = mk(kappa = 1),
  "refractory period 0.02" = mk(delta = 0.02),
  "terminal event (death hazard 0.3 x frailty)" = mk(death = 0.3),
  "unequal heterogeneity, experimental 0.5" = mk(nu1 = 0.5, nu0 = 1.5),
  "unequal dropout (50% experimental, 10% control)" = mk(drop1 = 0.5, drop0 = 0.1))
nrep <- as.integer(Sys.getenv("TRUE_REPS", "3"))
pick <- Sys.getenv("TRUE_PICK", "")
if (nzchar(pick)) sc <- sc[as.integer(strsplit(pick, ",")[[1]])]
res <- t(sapply(names(sc), function(k) {
  v <- sapply(seq_len(nrep), function(r) true_effect(sc[[k]], seed = 20273000 + r))
  c(rowMeans(v), lwyy_se = sd(v[1, ]) / sqrt(nrep), reps = nrep)
}))
print(signif(res, 5))
write.csv(data.frame(scenario = rownames(res), res), here("output", "v2", if (nzchar(pick)) "true_effects_refined.csv" else "true_effects.csv"), row.names = FALSE)
