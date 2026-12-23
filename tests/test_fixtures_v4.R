suppressPackageStartupMessages(library(here))
source(here("R", "core.R"))
source(here("R", "reference.R"))
z <- qnorm(0.975)
fails <- character(0)
ok <- function(lab, cond) {
  pass <- isTRUE(tryCatch(cond, error = function(e) FALSE))
  cat(sprintf("%-80s %s\n", lab, if (pass) "PASS" else "FAIL"))
  if (!pass) fails <<- c(fails, lab)
}
mk_events <- function(x, cens, id, t) list(x = x, cens = cens, y = tabulate(id, length(x)), id = id, t = t, n = length(x))
pair <- mk_events(rep(c(1, 0), each = 10), replace(rep(0.1, 20), c(1, 11), 1), c(1L, 11L), c(0.5, 0.7))
for (zz in z * c(1, sqrt(19 / 20))) {
  s <- score_set4(pair, zz)[[1]]
  ok(sprintf("pair with a hole at ratio 1 gives (0,1) u (1,inf), cutoff %.4f", zz), s$ncomp == 2 && isTRUE(s$zero_var_point) && is.infinite(s$comps[1, 1]) && is.infinite(s$comps[2, 2]) && abs(s$comps[1, 2]) < 1e-7 && abs(s$comps[2, 1]) < 1e-7 && s$comps[1, "upper_closed"] == 0 && s$comps[2, "lower_closed"] == 0)
  ok(sprintf("pair, exact polynomial reference agrees, cutoff %.4f", zz), isTRUE(ref_audit(pair, s, zz)$ok))
}
ok("pair, score test at ratio 1 is undefined", is.na(T_at(pair, 0)))
dn <- mk_events(rep(c(1, 0), each = 10), replace(rep(0.1, 20), 11, 1), 11L, 0.7)
s <- score_set4(dn, z)[[1]]
ok("no overlap gives an unavailable set, not an empty one", s$status == "unavailable" && s$type == "unavailable")
ok("no overlap gives no score statistic", is.na(T_at(dn, 0)))
r <- analyse4(dn, list(truth = 1, target_nb = 1, target_crude = 1, shape = 1.5, brnb = FALSE), nperm = 20)
ok("no overlap marks the LWYY methods unavailable with reason", all(r$status[c(1:6, 12:17)] %in% c("no overlap")))
empty <- make_complete(rep(0, 10), rep(1, 10))
s <- score_set4(empty, z)[[1]]
ok("everywhere-defined empty set", s$type == "empty" && !isTRUE(s$zero_var_point) && is.finite(T_at(empty, 0)))
und <- make_complete(rep(1, 10), rep(1, 10))
s <- score_set4(und, z)[[1]]
ok("empty set with an undefined point is a separate type", s$type == "empty with undefined point")
dd <- make_complete(rep(1, 10), rep(0, 10))
ok("ag_parts at b = 40 matches the independent mask reference", { u <- ag_parts(40, dd); abs(u$U / sqrt(sum(u$W^2)) - ref_score(dd, 40)$T) < 1e-9 })
ok("score_grid at b = 40 matches the independent mask reference", abs(T_at(dd, 40) - sqrt(10)) < 1e-9)
db <- pair; db$cens[11] <- 0.6; db$id <- c(11L, 1L); db$t <- c(0.5, 0.7); db$y <- tabulate(db$id, 20)
ok("positive totals but overlap in 1 arm only gives a boundary fit", is.na(ag_fit(db)) && is.finite(T_at(db, 0)) && all(db$y[c(1, 11)] > 0))
d3 <- make_complete(c(4, 3, 3, 2, 0), c(4, 3, 3, 2, 0))
s3 <- score_set4(d3, z)[[1]]
ok("Example 3, convex branch, 3 components", s3$branch == "convex" && s3$ncomp == 3 && abs(exp(s3$comps[3, 1]) - 72.175917185) < 1e-6)
g3 <- general_search(d3, z, score_set4(d3, z)[[1]]$bhat, FALSE, tail_limits(d3))
ok("Example 3, general branch agrees with convex branch", max(abs(g3$comps[, 1:2] - s3$comps[, 1:2])[is.finite(s3$comps[, 1:2])]) < 1e-8)
dm <- make_complete(c(12, 0, 1, 2, 27, 3, 5, 3, 41, 2), c(3, 5, 1, 0, 0, 0, 0, 0, 2, 0))
sm <- score_set4(dm, z * c(1, 1.96 / z))
ok("Example 4 at the normal cutoff has a narrow gap", sm[[1]]$ncomp == 2 && abs(exp(sm[[1]]$comps[1, 2]) - 0.361250828) < 1e-7)
ok("Example 4 at 1.96 is the whole line", sm[[2]]$type == "whole line")
o <- optimize(function(b) T_at(dm, b)^2, c(-1.04, -0.98), maximum = TRUE, tol = 1e-14)
st <- score_set4(make_complete(c(12, 0, 1, 2, 27, 3, 5, 3, 41, 2), c(3, 5, 1, 0, 0, 0, 0, 0, 2, 0) + c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0)), sqrt(o$objective))[[1]]
ok("tangent at the cutoff is flagged as near equality", isTRUE(st$near))
x <- c(rep(0, 10), rep(1, 10)); late_c <- rep(1:3, c(7, 6, 6)); late_t <- rep(11:15, c(1, 1, 0, 0, 0))
id <- c(16, 17, late_c, late_t); tt <- c(0.1, 0.2, 0.3 + seq_along(c(late_c, late_t)) / 100)
cens <- rep(0.25, 20); cens[c(1:3, 11:15)] <- 1
d1 <- mk_events(x, cens, id, tt)
s1 <- score_set4(d1, z)[[1]]
ok("Example 1 roots at the normal cutoff", s1$ncomp == 2 && max(abs(exp(c(s1$comps[1, 1:2], s1$comps[2, 1])) - c(0.004516299, 0.416775483, 3.464929673))) < 1e-8)
ok("Example 1 exact reference agrees", isTRUE(ref_audit(d1, s1, z)$ok))
mkm <- function(leave) { later <- c(8, 6, 6, 4, 0); ids <- c(rep(1:5, later), rep(11:15, later)); cens <- rep(1, 20); if (leave) cens[c(6:10, 16:20)] <- 0.1
  mk_events(rep(c(1, 0), each = 10), cens, c(1L, 11L, ids), c(0.02, 0.03, 0.2 + 0.79 * seq_along(ids) / length(ids))) }
s5a <- score_set4(mkm(FALSE), z)[[1]]; s5b <- score_set4(mkm(TRUE), z)[[1]]
ok("Example 5 all followed is the whole line", s5a$type == "whole line")
ok("Example 5 with dropout has 3 components and agrees with the exact reference", s5b$ncomp == 3 && isTRUE(ref_audit(mkm(TRUE), s5b, z)$ok))
set.seed(20278000); bad6 <- 0; bad17 <- 0; nchk <- 0; nest <- 0
for (k in 1:15) {
  sp <- list(n = 16, ptrt = 0.5, mu = 3, shape = 1.5, frailty = "gamma", nu1 = 1.5, nu0 = 1.5, rr = 1, drop1 = 0.4, drop0 = 0.4, droptype = "uniform", entry = "none", death = 0, kappa = 0, delta = 0)
  d <- sim_data2(sp); if (sum(overlap_totals(d)[1:2]) == 0) next
  zz <- z * c(1, sqrt(15 / 16)); ss <- score_set4(d, zz)
  if (ss[[1]]$status != "constructed" || ss[[2]]$status != "constructed") next
  probes <- c(-6, -3, -1, -0.3, 0, 0.3, 1, 3, 6, if (nrow(ss[[1]]$comps)) ss[[1]]$comps[, 1:2][is.finite(ss[[1]]$comps[, 1:2])] + 1e-4 else numeric(0))
  tv <- ref_score(d, probes)$T
  m6 <- vapply(probes, function(b) in_set(ss[[1]], b), logical(1)); m17 <- vapply(probes, function(b) in_set(ss[[2]], b), logical(1))
  ok6 <- !is.na(tv) & abs(abs(tv) - zz[1]) > 1e-8; ok17 <- !is.na(tv) & abs(abs(tv) - zz[2]) > 1e-8
  bad6 <- bad6 + sum(m6[ok6] != (abs(tv[ok6]) <= zz[1])); bad17 <- bad17 + sum(m17[ok17] != (abs(tv[ok17]) <= zz[2]))
  nest <- nest + sum(m17 & !m6); nchk <- nchk + 1
}
ok(sprintf("method 6 components match the independent statistic at probes (%d data sets)", nchk), bad6 == 0 && nchk > 5)
ok("method 17 components match the independent statistic at probes", bad17 == 0)
ok("method 17 set is nested in the method 6 set at probes", nest == 0)
r <- list(status = rep("ok", 19), stat = rep(0, 19), df = rep(Inf, 19), est = rep(0, 19), se = rep(1, 19), pperm = c(up = 1, lo = 1), beta = 0, bnb = 0, bcr = 0, n = 20, t0 = 0, tb = 0, extra = list(), sets = list(list(status = "constructed", type = "bounded", comps = cbind(lower = -1, upper = 1, lower_closed = 1, upper_closed = 1), near = FALSE, tail_conflict = FALSE), list(status = "constructed", type = "bounded", comps = cbind(lower = -1, upper = 1, lower_closed = 1, upper_closed = 1), near = FALSE, tail_conflict = FALSE)))
ok("Wald with zero variance is unavailable", { e <- new.env(); a <- analyse4(make_complete(c(1, 1, 1), c(1, 1, 1)), list(truth = 1, target_nb = 1, target_crude = 1, shape = 1.5, brnb = FALSE), nperm = 10); all(a$status[c(1:5, 12:16)] != "ok") })
RNGkind("L'Ecuyer-CMRG"); set.seed(20278100); ds <- .Random.seed
sp <- list(n = 20, ptrt = 0.5, mu = 2, shape = 1.5, frailty = "gamma", nu1 = 1.5, nu0 = 1.5, rr = 0.5, drop1 = 0.3, drop0 = 0.3, droptype = "uniform", entry = "none", death = 0, kappa = 0, delta = 0, brnb = FALSE, truth = 0.5, target_nb = 0.5, target_crude = 0.5)
recs <- lapply(1:8, function(i) { s1 <- parallel::nextRNGSubStream(ds); for (j in seq_len(2 * i - 2)) s1 <- parallel::nextRNGSubStream(s1); run_rep4(sp, i, s1, parallel::nextRNGSubStream(s1))$methods })
mr <- do.call(rbind, recs)
ok("P(covers) = P(available at truth) - P(reject at truth) for every method with a test at the truth", { a <- tapply(mr$avail_truth, mr$method, mean); rj <- tapply(ifelse(is.na(mr$rej_truth), 0, mr$rej_truth), mr$method, mean); cv <- tapply(mr$cover_truth, mr$method, mean); all(is.na(a[c("9", "11")])) && !anyNA(a[setdiff(names(a), c("9", "11"))]) && max(abs(cv - (a - rj)), na.rm = TRUE) < 1e-12 })
o1 <- { s1 <- parallel::nextRNGSubStream(ds); run_rep4(sp, 1, s1, parallel::nextRNGSubStream(s1)) }
o2 <- { s1 <- parallel::nextRNGSubStream(ds); run_rep4(sp, 1, s1, parallel::nextRNGSubStream(s1)) }
ok("a replicate replays exactly from its stored seeds", identical(o1$methods, o2$methods) && identical(o1$comps, o2$comps))
if (length(fails)) stop(paste(length(fails), "fixture failures:", paste(fails, collapse = "; ")))
cat("All fixtures passed\n")
