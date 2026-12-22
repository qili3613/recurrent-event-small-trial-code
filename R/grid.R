build_grid <- function() {
  base <- list(block = "core", n = 20, ptrt = 0.5, mu = 8, shape = 1.5, frailty = "gamma", nu1 = 1.5, nu0 = 1.5, rr = 1, drop1 = 0.3, drop0 = 0.3, droptype = "uniform", entry = "none", death = 0, kappa = 0, delta = 0, brnb = TRUE, reps = 5000, type = "sim")
  mk <- function(...) { s <- base; a <- list(...); s[names(a)] <- a; as.data.frame(s, stringsAsFactors = FALSE) }
  L <- list()
  for (n in c(16, 20, 30, 40)) for (m in c(2, 8)) L[[length(L) + 1]] <- mk(block = "decision", n = n, mu = m, reps = 10000)
  for (n in c(12, 16, 20, 30, 40, 60, 100)) for (v in c(0.5, 1.5, 3)) for (m in c(2, 8)) if (!(v == 1.5 && n %in% c(16, 20, 30, 40))) L[[length(L) + 1]] <- mk(n = n, nu1 = v, nu0 = v, mu = m)
  for (m in c(2, 8)) L[[length(L) + 1]] <- mk(n = 150, mu = m)
  for (n in c(12, 20, 40)) L[[length(L) + 1]] <- mk(n = n, nu1 = 0, nu0 = 0, frailty = "none")
  for (n in c(16, 20, 40)) {
    L[[length(L) + 1]] <- mk(block = "alloc 2:1", n = n, ptrt = 2 / 3)
    L[[length(L) + 1]] <- mk(block = "alloc 3:1", n = n, ptrt = 3 / 4)
    L[[length(L) + 1]] <- mk(block = "unequal heterogeneity, experimental 0.5", n = n, nu1 = 0.5, nu0 = 1.5)
    L[[length(L) + 1]] <- mk(block = "unequal heterogeneity, experimental 1.5", n = n, nu1 = 1.5, nu0 = 0.5)
    L[[length(L) + 1]] <- mk(block = "2:1 and unequal heterogeneity, experimental 0.5", n = n, ptrt = 2 / 3, nu1 = 0.5, nu0 = 1.5)
    L[[length(L) + 1]] <- mk(block = "2:1 and unequal heterogeneity, experimental 1.5", n = n, ptrt = 2 / 3, nu1 = 1.5, nu0 = 0.5)
    L[[length(L) + 1]] <- mk(block = "lognormal frailty", n = n, frailty = "lognormal")
    L[[length(L) + 1]] <- mk(block = "two-point frailty", n = n, frailty = "twopoint")
    L[[length(L) + 1]] <- mk(block = "decreasing baseline", n = n, shape = 0.5)
    L[[length(L) + 1]] <- mk(block = "constant baseline", n = n, shape = 1)
    L[[length(L) + 1]] <- mk(block = "constant baseline, no dropout", n = n, shape = 1, drop1 = 0, drop0 = 0)
    L[[length(L) + 1]] <- mk(block = "increasing baseline, no dropout", n = n, drop1 = 0, drop0 = 0)
    L[[length(L) + 1]] <- mk(block = "sparse events m 0.5", n = n, mu = 0.5)
    L[[length(L) + 1]] <- mk(block = "dense events m 30", n = n, mu = 30)
    L[[length(L) + 1]] <- mk(block = "dropout 50%", n = n, drop1 = 0.5, drop0 = 0.5)
    L[[length(L) + 1]] <- mk(block = "early-heavy dropout", n = n, droptype = "early")
    L[[length(L) + 1]] <- mk(block = "unequal dropout", n = n, drop1 = 0.5, drop0 = 0.1)
    L[[length(L) + 1]] <- mk(block = "staggered entry", n = n, entry = "staggered")
    L[[length(L) + 1]] <- mk(block = "event dependence", n = n, kappa = 1)
    L[[length(L) + 1]] <- mk(block = "refractory period", n = n, delta = 0.02)
    L[[length(L) + 1]] <- mk(block = "terminal event", n = n, death = 0.3)
  }
  for (n in c(16, 20, 30, 40)) L[[length(L) + 1]] <- mk(block = "CGD resampling", n = n, type = "cgd", frailty = "empirical", shape = 1, mu = NA, nu1 = NA, nu0 = NA)
  for (n in c(12, 16, 20, 30, 40, 60, 100)) for (v in c(0.5, 1.5, 3)) for (m in c(2, 8)) L[[length(L) + 1]] <- mk(block = "power", n = n, nu1 = v, nu0 = v, mu = m, rr = 0.5, reps = 2000)
  for (rr in c(0.8, 0.3)) for (n in c(20, 40, 100)) for (m in c(2, 8)) L[[length(L) + 1]] <- mk(block = "power", n = n, mu = m, rr = rr, reps = 2000)
  for (n in c(20, 40)) {
    L[[length(L) + 1]] <- mk(block = "power, alloc 2:1", n = n, ptrt = 2 / 3, rr = 0.5, reps = 2000)
    L[[length(L) + 1]] <- mk(block = "power, unequal heterogeneity, experimental 0.5", n = n, nu1 = 0.5, nu0 = 1.5, rr = 0.5, reps = 2000)
    L[[length(L) + 1]] <- mk(block = "power, unequal dropout", n = n, drop1 = 0.5, drop0 = 0.1, rr = 0.5, reps = 2000)
  }
  for (n in c(20, 40)) {
    L[[length(L) + 1]] <- mk(block = "power, event dependence", n = n, kappa = 1, rr = 0.5, reps = 2000)
    L[[length(L) + 1]] <- mk(block = "power, refractory period", n = n, delta = 0.02, rr = 0.5, reps = 2000)
    L[[length(L) + 1]] <- mk(block = "power, terminal event", n = n, death = 0.3, rr = 0.5, reps = 2000)
  }
  for (rr in c(1, 0.5)) for (n in c(20, 40)) {
    L[[length(L) + 1]] <- mk(block = if (rr == 1) "unequal dropout, constant baseline" else "power, unequal dropout, constant baseline", n = n, shape = 1, drop1 = 0.5, drop0 = 0.1, rr = rr, reps = if (rr == 1) 5000 else 2000)
    L[[length(L) + 1]] <- mk(block = if (rr == 1) "sparse events m 0.5, alloc 3:1" else "power, sparse events m 0.5, alloc 3:1", n = n, mu = 0.5, ptrt = 3 / 4, rr = rr, reps = if (rr == 1) 5000 else 2000)
  }
  L[[length(L) + 1]] <- mk(block = "crude-null diagnostic, unequal dropout", n = 20, drop1 = 0.5, drop0 = 0.1, rr = 1.0601503759, reps = 5000)
  L[[length(L) + 1]] <- mk(block = "crude-null diagnostic, unequal dropout", n = 40, drop1 = 0.5, drop0 = 0.1, rr = 1.0601503759, reps = 5000)
  grid <- do.call(rbind, L)
  grid$cell <- seq_len(nrow(grid))
  grid$seed <- 20270000 + grid$cell
  grid$ext_seed <- 20290000 + grid$cell
  grid$truth <- grid$rr
  grid$truth[grid$block == "power, event dependence"] <- 0.477782722
  grid$truth[grid$block == "power, refractory period"] <- 0.5705231567
  grid$target_nb <- grid$truth
  grid$target_crude <- grid$truth
  ud <- grid$block %in% c("unequal dropout", "power, unequal dropout")
  grid$target_nb[ud & grid$rr == 1] <- 0.89291403409
  grid$target_crude[ud & grid$rr == 1] <- 0.94326241135
  grid$target_nb[ud & grid$rr == 0.5] <- 0.4530591017
  grid$target_crude[ud & grid$rr == 0.5] <- 0.47163120567
  cn <- grid$block == "crude-null diagnostic, unequal dropout"
  grid$target_nb[cn] <- 0.9455176902
  grid$target_crude[cn] <- 1
  pw <- data.frame(block = c(rep("power", 6), "power, alloc 2:1", "power, unequal heterogeneity, experimental 0.5", "power, sparse events m 0.5, alloc 3:1"),
    mu = c(2, 8, 2, 8, 2, 8, 8, 8, 0.5), nu1 = c(0.5, 0.5, 1.5, 1.5, 3, 3, 1.5, 0.5, 1.5),
    target = c(0.5025502200, 0.5044430140, 0.5041394483, 0.5045653848, 0.5046616475, 0.5039689669, 0.5045657301, 0.5046937268, 0.5021079461))
  for (i in seq_len(nrow(pw))) {
    k <- grid$block == pw$block[i] & grid$mu == pw$mu[i] & grid$nu1 == pw$nu1[i] & grid$rr == 0.5
    stopifnot(any(k))
    grid$target_nb[k] <- pw$target[i]
  }
  pr <- data.frame(rr = c(0.8, 0.8, 0.3, 0.3), mu = c(2, 8, 2, 8), target = c(0.8022612044, 0.8022705182, 0.3039593949, 0.3048335010))
  for (i in seq_len(nrow(pr))) {
    k <- grid$block == "power" & grid$rr == pr$rr[i] & grid$mu == pr$mu[i] & grid$nu1 == 1.5
    stopifnot(any(k))
    grid$target_nb[k] <- pr$target[i]
  }

  extra <- c("power, event dependence" = 0.481086016568429,
             "power, refractory period" = 0.573271925996133,
             "power, terminal event" = 0.501057575210743)
  take <- grid$block %in% names(extra)
  stopifnot(sum(take) == 6, all(grid$cell[take] == 175:180))
  grid$target_nb[take] <- unname(extra[grid$block[take]])
  grid$nb_target_known <- TRUE
  grid$crude_target_known <- TRUE
  grid$changing_risk <- !(grid$drop1 == 0 & grid$drop0 == 0 & grid$entry == "none" & grid$death == 0 & grid$type == "sim")
  grid
}
