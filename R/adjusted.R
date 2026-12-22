suppressPackageStartupMessages({
  library(here)
  library(survival)
  library(MASS)
  library(parallel)
})
source(here::here("R", "functions2.R"))
source(here::here("R", "nb_rule.R"))

sim_adj <- function(s) {
  n <- s$n
  x <- c(rep(1, n / 2), rep(0, n / 2))
  z <- draw_frailty(n, rep(s$nu, n), "gamma")
  b0 <- rpois(n, z * s$mu)
  cens <- ifelse(runif(n) < 0.3, runif(n), 1)
  y <- rpois(n, z * s$mu * s$rr^x * cens^1.5)
  id <- rep(seq_len(n), y)
  tt <- cens[id] * runif(length(id))^(1 / 1.5)
  list(x = x, cens = cens, y = y, id = id, t = tt, n = n, lb = log(b0 + 0.5))
}

cp_data <- function(d) {
  ev <- data.frame(id = d$id, t = d$t)
  ev <- ev[order(ev$id, ev$t), ]
  ce <- data.frame(id = seq_len(d$n), t = d$cens)
  all <- rbind(cbind(ev, event = 1), cbind(ce, event = 0))
  all <- all[order(all$id, all$t, -all$event), ]
  all$start <- ave(all$t, all$id, FUN = function(v) c(0, head(v, -1)))
  all <- all[all$t > all$start | all$event == 1, ]
  all$x <- d$x[all$id]
  all$lb <- d$lb[all$id]
  all
}

cox_at <- function(cp, form, b) {
  f <- coxph(form, data = cp, init = b, control = coxph.control(iter.max = 0), ties = "breslow")
  rowsum(residuals(f, type = "score"), cp$id, reorder = TRUE)
}

fit_cox <- function(cp, form, n) {
  f <- tryCatch(suppressWarnings(coxph(form, data = cp, ties = "breslow")), error = function(e) NULL)
  if (is.null(f) || any(!is.finite(coef(f))) || any(abs(coef(f)) > 15)) return(NULL)
  b <- coef(f)
  p <- length(b)
  W <- matrix(0, n, p)
  Wf <- cox_at(cp, form, b)
  W[as.integer(rownames(Wf)), ] <- Wf
  h <- 1e-5
  A <- array(0, c(n, p, p))
  for (j in seq_len(p)) {
    e <- rep(0, p); e[j] <- h
    Wp <- matrix(0, n, p); Wm <- matrix(0, n, p)
    a <- cox_at(cp, form, b + e); Wp[as.integer(rownames(a)), ] <- a
    a <- cox_at(cp, form, b - e); Wm[as.integer(rownames(a)), ] <- a
    A[, , j] <- -(Wp - Wm) / (2 * h)
  }
  I <- apply(A, c(2, 3), sum)
  Ii <- tryCatch(solve(I), error = function(e) NULL)
  if (is.null(Ii)) return(NULL)
  Vr <- Ii %*% crossprod(W) %*% Ii
  M <- matrix(0, p, p)
  ok <- TRUE
  for (i in seq_len(n)) {
    Hi <- matrix(A[i, , ], p, p) %*% Ii
    G <- tryCatch(solve(diag(p) - Hi), error = function(e) NULL)
    if (is.null(G)) { ok <- FALSE; break }
    g <- G %*% W[i, ]
    M <- M + g %*% t(g)
  }
  Vmd <- if (ok) Ii %*% M %*% Ii else matrix(NA, p, p)
  jk <- sapply(seq_len(n), function(i) {
    cpi <- cp[cp$id != i, ]
    if (length(unique(cpi$x[cpi$event == 1])) < 2) return(NA)
    fi <- tryCatch(suppressWarnings(coxph(form, data = cpi, ties = "breslow")), error = function(e) NULL)
    if (is.null(fi) || any(!is.finite(coef(fi))) || any(abs(coef(fi)) > 15)) NA else unname(coef(fi)[1])
  })
  vjk <- if (any(is.na(jk))) NA else (n - 1) / n * sum((jk - mean(jk))^2)
  c(b = unname(b[1]), vr = Vr[1, 1], vmd = Vmd[1, 1], vjk = unname(vjk))
}

adj_methods <- c("Robust Wald z", "MD t", "Jackknife t", "NB Wald")

analyse_adj <- function(d, beta) {
  n <- d$n
  out <- matrix(NA, 2, 4, dimnames = list(c("unadjusted", "adjusted"), adj_methods))
  lo <- out; up <- out
  if (sum(d$y[d$x == 1]) == 0 || sum(d$y[d$x == 0]) == 0) return(list(lo = lo, up = up))
  cp <- cp_data(d)
  forms <- list(Surv(start, t, event) ~ x, Surv(start, t, event) ~ x + lb)
  dat <- data.frame(y = d$y, x = d$x, lb = d$lb, lt = log(d$cens))
  nbf <- list(y ~ x + offset(lt), y ~ x + lb + offset(lt))
  for (k in 1:2) {
    df <- n - 1 - k
    r <- fit_cox(cp, forms[[k]], n)
    if (!is.null(r)) {
      se <- sqrt(c(r["vr"], r["vmd"], r["vjk"]))
      q <- c(qnorm(0.975), qt(0.975, df), qt(0.975, df))
      ok <- is.finite(se) & se >= 1e-8
      lo[k, 1:3][ok] <- (r["b"] - q * se)[ok]
      up[k, 1:3][ok] <- (r["b"] + q * se)[ok]
    }
    f <- nb_fit(nbf[[k]], dat)
    if (f$status == "ok") {
      cf <- f$cf[2, 1:2]
      if (cf[2] >= 1e-8) { lo[k, 4] <- cf[1] - qnorm(0.975) * cf[2]; up[k, 4] <- cf[1] + qnorm(0.975) * cf[2] }
    }
  }
  list(lo = lo, up = up)
}

run_adj_cell <- function(s, reps, seed) {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  beta <- log(s$rr)
  res <- mclapply(seq_len(reps), function(r) {
    d <- sim_adj(s)
    a <- analyse_adj(d, beta)
    av <- !is.na(a$lo) & !is.na(a$up)
    c(rlo = as.vector(av & a$up < 0), rhi = as.vector(av & a$lo > 0), avail = as.vector(av),
      cover = as.vector(av & a$lo <= beta & a$up >= beta), width = as.vector(ifelse(av, a$up - a$lo, NA_real_)))
  }, mc.cores = 4, mc.set.seed = TRUE)
  do.call(rbind, res)
}

if (sys.nframe() == 0) {
  grid <- expand.grid(n = c(20, 40, 100), rr = c(1, 0.5))
  grid$nu <- 1.5; grid$mu <- 8
  grid$reps <- ifelse(grid$rr == 1, 5000, 2000)
  dir.create(here::here("output", "v2", "adjusted"), showWarnings = FALSE, recursive = TRUE)
  reps_override <- as.integer(Sys.getenv("ADJ_REPS", "0"))
  for (i in seq_len(nrow(grid))) {
    s <- as.list(grid[i, ])
    reps <- if (reps_override > 0) reps_override else s$reps
    t0 <- Sys.time()
    m <- run_adj_cell(s, reps, 20271000 + i)
    saveRDS(list(s = s, m = m, seed = 20271000 + i), here::here("output", "v2", "adjusted", sprintf("adj_%02d.rds", i)))
    cat(i, s$n, s$rr, reps, round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "\n")
  }
}
