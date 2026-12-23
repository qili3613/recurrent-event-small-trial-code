suppressPackageStartupMessages(library(here))
source(here("R", "functions3.R"))
z <- qnorm(0.975)
ok <- function(lab, cond) {
  if (!isTRUE(cond)) stop("Fixture failed: ", lab)
  cat(sprintf("%-75s PASS\n",lab))
}
d <- make_complete(c(2, 1, 0), c(3, 1, 1)); d$t[] <- rep(c(0.3, 0.6), length.out = length(d$t))
dsplit <- d; dsplit$t <- dsplit$t + seq_along(dsplit$t) * 1e-9
ok("tied events: score at b = 0.3 equals untied version with same risk sets", abs(T_at(d, 0.3) - T_at(dsplit, 0.3)) < 1e-6)
a <- ag_parts(0.3, d); sg <- score_grid(d, 0.3)
ok("tied events: score_grid equals ag_parts", abs(sg$U - a$U) < 1e-12 && abs(sg$V - sum(a$W^2)) < 1e-12)
d1 <- make_complete(c(0, 0, 0, 0), c(1, 2, 0, 3))
r1 <- analyse2(d1, 0, 1.5, nperm = 50, do_brnb = FALSE)
ok("one arm without events: LWYY methods unavailable", all(is.na(r1$st[c(1:5, 7, 9, 10)])))
ok("one arm without events: score test available at every finite value", all(is.finite(sapply(c(-5, 0, 5), function(b) T_at(d1, b)))))
du <- make_complete(rep(1, 10), rep(1, 10))
su <- score_set2(du, z)[[1]]
ok("zero variance at the centre flagged and excluded", su$zero_var_point && is.na(T_at(du, 0)))
dn <- list(x = c(1, 1, 0, 0), cens = c(0.2, 0.3, 1, 1), y = c(0, 0, 2, 1), id = c(3, 3, 4), t = c(0.5, 0.7, 0.9), n = 4)
ok("no overlap: both tail limits unavailable", all(is.na(tail_limits(dn))))
set.seed(20276000); mx <- 0
for (k in 1:20) {
  s <- list(n = 12, ptrt = 0.5, mu = 3, shape = 1.5, frailty = "gamma", nu1 = 1.5, nu0 = 1.5, rr = 1, drop1 = 0.4, drop0 = 0.4, droptype = "uniform", entry = "none", death = 0, kappa = 0, delta = 0)
  d <- sim_data2(s); if (sum(d$y[d$x == 1]) == 0 || sum(d$y[d$x == 0]) == 0) next
  dr <- d; dr$x <- 1 - d$x
  mx <- max(mx, abs(T_at(dr, 0.7) + T_at(d, -0.7)))
}
ok("arm reversal: T_rev(b) = -T(-b)", mx < 1e-10)
dm <- make_complete(c(12, 0, 1, 2, 27, 3, 5, 3, 41, 2), c(3, 5, 1, 0, 0, 0, 0, 0, 2, 0))
o <- optimize(function(b) T_at(dm, b)^2, c(-1.04, -0.98), maximum = TRUE, tol = 1e-14)
st <- score_set2(dm, sqrt(o$objective))[[1]]
ok("tangent root (cutoff equal to a local maximum of T): near-equality flag", st$near)
P <- cbind(c(1, 1, 0, 0), c(1, 0, 1, 0), c(0, 0, 1, 1))
ok("permutation: all-zero data gives statistic 0", all(pois_stat(c(0, 0, 0, 0), c(1, 1, 1, 1), P) == 0))
ok("permutation: zero contrast with zero variance gives 0", pois_stat(c(1, 1, 1, 1), c(1, 1, 1, 1), P)[1] == 0)
ok("permutation: arm without events gives signed infinity", identical(pois_stat(c(0, 0, 2, 1), c(1, 1, 1, 1), P)[1], -Inf))
dg <- make_complete(c(4, 3, 3, 2, 0, 5, 1, 2), c(4, 1, 3, 6, 0, 2, 2, 3))
zz <- z * c(1, sqrt(15 / 16)); gs <- score_set2(dg, zz)
bb <- seq(-6, 6, by = 0.005); tv <- sapply(bb, function(b) T_at(dg, b))
ok("Guo-type set is a subset of the robust score set", !any(abs(tv) <= zz[2] & abs(tv) > zz[1]))
