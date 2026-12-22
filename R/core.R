source(here::here("R", "functions3.R"))

core_version <- "v5.0"
gap_strict_nb <- TRUE

ag_parts <- function(b, d, resid = TRUE) {
  x <- d$x
  xe <- x[d$id]
  c0 <- sort(d$cens[x == 0])
  c1 <- sort(d$cens[x == 1])
  r0 <- length(c0) - findInterval(d$t, c0, left.open = TRUE)
  r1 <- length(c1) - findInterval(d$t, c1, left.open = TRUE)
  e <- exp(b)
  s0 <- r0 + r1 * e
  p <- ifelse(r1 > 0 & r0 > 0, r1 * e / s0, as.numeric(r1 > 0))
  q <- ifelse(r1 > 0 & r0 > 0, r0 / s0, as.numeric(r0 > 0))
  xp <- ifelse(xe == 1, q, -p)
  xp[r1 == 0 | r0 == 0] <- 0
  out <- list(U = sum(xp), I = sum((p * q)[r1 > 0 & r0 > 0]))
  if (resid) {
    o <- order(d$t)
    ov <- (r1 > 0 & r0 > 0)[o]
    a1 <- c(0, cumsum(ifelse(ov, e * q[o] / s0[o], 0)))
    a0 <- c(0, cumsum(ifelse(ov, -p[o] / s0[o], 0)))
    j <- findInterval(d$cens, d$t[o]) + 1
    own <- numeric(d$n)
    if (length(d$id)) {
      s <- rowsum(xp, d$id, reorder = TRUE)
      own[as.integer(rownames(s))] <- s[, 1]
    }
    out$W <- own - ifelse(x == 1, a1[j], a0[j])
  }
  out
}

overlap_totals <- function(d) {
  if (!length(d$t)) return(c(O1 = 0, O0 = 0, K = 0))
  c0 <- sort(d$cens[d$x == 0]); c1 <- sort(d$cens[d$x == 1])
  r0 <- length(c0) - findInterval(d$t, c0, left.open = TRUE)
  r1 <- length(c1) - findInterval(d$t, c1, left.open = TRUE)
  ov <- r0 > 0 & r1 > 0
  xe <- d$x[d$id]
  c(O1 = sum(ov & xe == 1), O0 = sum(ov & xe == 0), K = length(unique(round((r1 / r0)[ov], 12))))
}

ag_fit <- function(d, start = 0) {
  ot <- overlap_totals(d)
  if (ot["O1"] == 0 || ot["O0"] == 0) return(NA_real_)
  b <- start
  step <- Inf
  for (k in 1:100) {
    a <- ag_parts(b, d, resid = FALSE)
    step <- a$U / a$I
    if (!is.finite(step)) return(NA_real_)
    step <- max(min(step, 2), -2)
    b <- b + step
    if (abs(b) > 30) return(NA_real_)
    if (abs(step) < 1e-10) break
  }
  if (abs(step) > 1e-6) NA_real_ else b
}

var_zero_at <- function(d, b) {
  v <- score_grid(d, c(b - 0.1, b, b + 0.1))$V
  v[2] <= 1e-12 * max(v[c(1, 3)]) || v[2] == 0
}

T_at <- function(d, b) {
  s <- score_grid(d, b)
  if (!(s$V > 0)) return(NA_real_)
  if (var_zero_at(d, b)) return(NA_real_)
  s$U / sqrt(s$V)
}

common_risk <- function(d) {
  if (!length(d$t)) return(FALSE)
  all(d$cens >= max(d$t))
}

seg_components <- function(edges_b, int_acc, pt_acc) {
  nI <- length(int_acc)
  comps <- list(); cur <- NULL
  close_cur <- function() if (!is.null(cur)) comps[[length(comps) + 1]] <<- cur
  for (k in seq_len(nI)) {
    lo <- edges_b[k]; hi <- edges_b[k + 1]
    if (int_acc[k]) {
      if (is.null(cur)) cur <- c(lower = lo, upper = hi, lower_closed = if (k > 1) as.numeric(pt_acc[k - 1]) else 0, upper_closed = 0)
      else { cur["upper"] <- hi; cur["upper_closed"] <- 0 }
    } else { close_cur(); cur <- NULL }
    if (k < nI) {
      if (pt_acc[k]) {
        if (!is.null(cur)) { cur["upper"] <- hi; cur["upper_closed"] <- 1 }
        else cur <- c(lower = hi, upper = hi, lower_closed = 1, upper_closed = 1)
        if (!int_acc[k + 1]) { close_cur(); cur <- NULL }
      } else { close_cur(); cur <- NULL }
    }
  }
  close_cur()
  if (!length(comps)) return(matrix(numeric(0), 0, 4, dimnames = list(NULL, c("lower", "upper", "lower_closed", "upper_closed"))))
  do.call(rbind, comps)
}

set_type <- function(comps, zv) {
  k <- nrow(comps)
  if (k == 0) return(if (zv) "empty with undefined point" else "empty")
  if (k >= 2) return("disconnected")
  lo <- comps[1, "lower"]; up <- comps[1, "upper"]
  if (is.infinite(lo) && is.infinite(up)) "whole line" else if (is.infinite(lo)) "unbounded below" else if (is.infinite(up)) "unbounded above" else "bounded"
}

general_search <- function(d, z, bhat, zv, tl) {
  rr <- score_roots(d, z, extra = if (is.finite(bhat)) bhat + c(-1e-6, 0, 1e-6) else numeric(0))
  r <- sort(unique(c(rr$roots, rr$near_pts)))
  if (zv) r <- sort(unique(c(r[abs(r - bhat) > 1e-9], bhat)))
  lo_acc <- is.finite(tl["lower"]) && abs(tl["lower"]) < z
  hi_acc <- is.finite(tl["upper"]) && abs(tl["upper"]) < z
  probe <- function(b) { s <- if (gap_fast_enabled) gap_search_grid(d,b) else score_grid(d, b); s$V > 0 & s$U^2 <= z^2 * s$V }
  ext_lo <- probe(rr$bmin); ext_hi <- probe(rr$bmax)
  conflict <- (ext_lo != lo_acc) || (ext_hi != hi_acc)
  if (conflict) {
    far <- c(seq(-600, -60, by = 2), seq(60, 600, by = 2))
    sf <- if (gap_fast_enabled) gap_search_grid(d,far) else score_grid(d,far)
    acc_far <- sf$V > 0 & sf$U^2 <= z^2 * sf$V
    lo_ok <- acc_far[1] == lo_acc; hi_ok <- acc_far[length(acc_far)] == hi_acc
    if (!(lo_ok && hi_ok)) return(list(status = "search failed", comps = NULL, near = rr$near, tail_conflict = TRUE))
    gf <- sf$U^2 - z^2 * sf$V
    for (k in seq_len(length(far) - 1)) if (abs(far[k + 1] - far[k]) < 3 && is.finite(gf[k]) && is.finite(gf[k + 1]) && sign(gf[k]) != sign(gf[k + 1]))
      r <- c(r, uniroot(function(b) G_fun(d, b, z), far[c(k, k + 1)], tol = 1e-12)$root)
    r <- sort(unique(r))
  }
  edges <- c(-Inf, r, Inf)
  nI <- length(edges) - 1
  int_acc <- logical(nI)
  for (k in seq_len(nI)) {
    if (k == 1) int_acc[k] <- lo_acc
    else if (k == nI) int_acc[k] <- hi_acc
    else int_acc[k] <- probe((edges[k] + edges[k + 1]) / 2)
  }
  if (nI == 1) int_acc[1] <- lo_acc && hi_acc && probe(if (is.finite(bhat)) bhat + 1 else 0)
  pt_acc <- vapply(r, function(b) if (zv && abs(b - bhat) < 1e-9) FALSE else { s <- if (gap_fast_enabled) gap_search_grid(d,b) else score_grid(d, b); s$V > 0 && s$U^2 <= z^2 * s$V * (1 + 1e-9) }, logical(1))
  list(status = "constructed", comps = seg_components(edges, int_acc, pt_acc), near = rr$near, tail_conflict = conflict)
}

convex_search <- function(d, z) {
  y1 <- d$y[d$x == 1]; y0 <- d$y[d$x == 0]
  a <- length(y1); cc <- length(y0); A <- sum(y1); B <- sum(y0); N <- A + B
  S <- sum((y1 - mean(y1))^2); V <- sum((y0 - mean(y0))^2)
  p0 <- A / N; q <- 1 / z^2
  Fp <- function(p) (1 - p)^2 / a + p^2 / cc + (S * (1 - p)^2 + V * p^2) / (A - N * p)^2
  toB <- function(p) ifelse(p <= 0, -Inf, ifelse(p >= 1, Inf, log(cc * p / (a * (1 - p)))))
  gaps <- list(); near <- FALSE
  for (side in list(c(0, p0), c(p0, 1))) {
    o <- optimize(Fp, side, tol = 1e-15)
    if (abs(o$objective - q) < 1e-12) near <- TRUE
    if (o$objective < q) {
      f <- function(p) Fp(p) - q
      lo_end <- if (side[1] == 0) 0 else side[1] + 1e-13
      hi_end <- if (side[2] == 1) 1 else side[2] - 1e-13
      l <- if (side[1] == 0 && f(0) < 0) 0 else uniroot(f, c(lo_end, o$minimum), tol = 1e-15)$root
      u <- if (side[2] == 1 && f(1) < 0) 1 else uniroot(f, c(o$minimum, hi_end), tol = 1e-15)$root
      gaps[[length(gaps) + 1]] <- c(l, u)
    }
  }
  r <- sort(unlist(lapply(gaps, function(g) g[g > 0 & g < 1])))
  bb <- toB(r)
  edges <- c(-Inf, bb, Inf)
  nI <- length(edges) - 1
  mid_p <- function(k) {
    lo <- if (k == 1) 0 else r[k - 1]; hi <- if (k == nI) 1 else r[k]
    (lo + hi) / 2
  }
  int_acc <- vapply(seq_len(nI), function(k) Fp(mid_p(k)) >= q, logical(1))
  pt_acc <- rep(TRUE, length(r))
  list(status = "constructed", comps = seg_components(edges, int_acc, pt_acc), near = near, tail_conflict = FALSE)
}

score_set4 <- function(d, zs) {
  tl <- tail_limits(d)
  ot <- overlap_totals(d)
  if (ot["O1"] + ot["O0"] == 0) {
    return(lapply(zs, function(z) list(status = "unavailable", branch = NA_character_, type = "unavailable", comps = NULL, ncomp = NA_integer_,
      lower_tail_accepted = NA, upper_tail_accepted = NA, zero_var_point = NA, near = NA, tail_conflict = NA, tails = tl, bhat = NA_real_)))
  }
  bhat <- tryCatch(uniroot(function(b) score_grid(d, b)$U, c(-30, 30), tol = 1e-13)$root, error = function(e) NA_real_)
  zv <- is.finite(bhat) && var_zero_at(d, bhat)
  y1 <- d$y[d$x == 1]; y0 <- d$y[d$x == 0]
  use_convex <- common_risk(d) && sum(y1) > 0 && sum(y0) > 0 && (sum((y1 - mean(y1))^2) + sum((y0 - mean(y0))^2)) > 0
  lapply(zs, function(z) {
    res <- if (use_convex) convex_search(d, z) else general_search(d, z, bhat, zv, tl)
    near_tail <- any(abs(abs(tl[is.finite(tl)]) - z) < 1e-9)
    if (res$status != "constructed") return(list(status = res$status, branch = "general", type = "search failed", comps = NULL, ncomp = NA_integer_,
      lower_tail_accepted = NA, upper_tail_accepted = NA, zero_var_point = zv, near = res$near || near_tail, tail_conflict = TRUE, tails = tl, bhat = bhat))
    cm <- res$comps
    list(status = "constructed", branch = if (use_convex) "convex" else "general", type = set_type(cm, zv), comps = cm, ncomp = nrow(cm),
      lower_tail_accepted = nrow(cm) > 0 && is.infinite(cm[1, "lower"]), upper_tail_accepted = nrow(cm) > 0 && is.infinite(cm[nrow(cm), "upper"]),
      zero_var_point = zv, near = isTRUE(res$near) || near_tail, tail_conflict = isTRUE(res$tail_conflict), tails = tl, bhat = bhat)
  })
}

in_set <- function(ss, b) {
  if (ss$status != "constructed" || is.null(ss$comps) || !nrow(ss$comps)) return(FALSE)
  cm <- ss$comps
  any((cm[, "lower"] < b | (cm[, "lower"] == b & cm[, "lower_closed"] == 1)) & (b < cm[, "upper"] | (cm[, "upper"] == b & cm[, "upper_closed"] == 1)))
}

source(here::here("R", "nb_rule.R"))

method_names4 <- method_names2
wald_ids <- c(1:5, 7, 9, 10, 12:16, 18, 19)

analyse4 <- function(d, s, nperm = 1000, alpha = 0.05, perm_seed = NULL) {
  n <- d$n; n1 <- sum(d$x == 1); n0 <- n - n1
  M <- length(method_names4)
  beta <- log(s$truth); bnb <- log(s$target_nb); bcr <- log(s$target_crude)
  est <- se <- stat <- dfv <- rep(NA_real_, M); dfv[] <- Inf
  status <- rep("not attempted", M)
  extra <- list()
  setw <- function(k, e, v, df) {
    if (is.finite(e) && is.finite(v) && v >= 1e-16) { est[k] <<- e; se[k] <<- sqrt(v); stat[k] <<- e / sqrt(v); dfv[k] <<- df; status[k] <<- "ok" }
    else status[k] <<- "nonpositive or nonfinite variance"
  }
  ot <- overlap_totals(d)
  diag <- c(cap = NA, neg = NA, hmin = NA, hmax = NA)
  welch <- function(v1, v0) if (v1 <= 0 || v0 <= 0) n - 2 else (v1 + v0)^2 / (v1^2 / (n1 - 1) + v0^2 / (n0 - 1))
  bhat <- ag_fit(d)
  if (is.finite(bhat)) {
    a <- ag_parts(bhat, d)
    h <- 1e-5
    dW <- (ag_parts(bhat + h, d)$W - ag_parts(bhat - h, d)$W) / (2 * h)
    Hraw <- -dW / a$I
    diag <- c(cap = sum(Hraw > 0.99), neg = sum(Hraw < 0), hmin = min(Hraw), hmax = max(Hraw))
    H <- pmin(Hraw, 0.99); H9 <- pmin(Hraw, 0.9)
    v <- sum(a$W^2) / a$I^2
    wm <- (a$W / (1 - H))^2 / a$I^2
    setw(1, bhat, v, Inf); setw(2, bhat, v * n / (n - 2), n - 2); setw(3, bhat, sum(wm), n - 2); setw(4, bhat, sum(a$W^2 / (1 - H)) / a$I^2, n - 2)
    setw(12, bhat, sum(wm), n - 1); setw(13, bhat, sum(wm), welch(sum(wm[d$x == 1]), sum(wm[d$x == 0])))
    setw(14, bhat, sum((a$W / (1 - H9))^2) / a$I^2, n - 2)
    bj <- if (gap_fast_enabled) gap_deletions(d,bhat) else vapply(seq_len(n), function(i) ag_fit(drop_one(d, i), start = bhat), numeric(1))
    if (all(is.finite(bj))) {
      dj <- (n - 1) / n * (bj - mean(bj))^2
      setw(5, bhat, sum(dj), n - 2); setw(15, bhat, sum(dj), n - 1); setw(16, bhat, sum(dj), welch(sum(dj[d$x == 1]), sum(dj[d$x == 0])))
    } else status[c(5, 15, 16)] <- "leave-one-out fit undefined"
  } else status[c(1:5, 12:16)] <- if (ot["O1"] + ot["O0"] == 0) "no overlap" else "boundary fit"
  zs <- qnorm(1 - alpha / 2) * c(1, sqrt((n - 1) / n))
  sets <- score_set4(d, zs)
  t0 <- T_at(d, 0); tb <- T_at(d, beta)
  for (k in c(6, 17)) {
    sc <- if (k == 6) 1 else sqrt(n / (n - 1))
    if (is.finite(t0)) { stat[k] <- t0 * sc; status[k] <- "ok" } else status[k] <- if (ot["O1"] + ot["O0"] == 0) "no overlap" else "undefined at null"
  }
  dat <- data.frame(y = d$y, x = d$x, lt = log(d$cens), lo = s$shape * log(d$cens))
  Y1 <- sum(d$y[d$x == 1]); Y0 <- sum(d$y[d$x == 0])
  nbw <- c(nb = NA, nb0 = NA, nbo = NA, br = NA)
  if (Y1 > 0 && Y0 > 0) {
    f1 <- nb_fit(y ~ x + offset(lt), dat)
    nbw["nb"] <- f1$warns
    if (f1$status == "ok") {
      setw(7, f1$cf[2, 1], f1$cf[2, 2]^2, Inf)
      vs <- tryCatch(sandwich::sandwich(f1$fit)[2, 2], error = function(e) NA_real_)
      setw(18, f1$cf[2, 1], vs, Inf)
      f0 <- nb_fit(y ~ 1 + offset(lt), dat); nbw["nb0"] <- f0$warns
      if (f0$status == "ok" && is.finite(f1$ll) && is.finite(f0$ll)) { stat[8] <- sign(f1$cf[2, 1]) * sqrt(max(0, 2 * (f1$ll - f0$ll))); status[8] <- "ok" } else status[8] <- paste("null fit", f0$status)
      if (abs(bnb) > 1e-12) {
        dat$ltb <- dat$lt + bnb * dat$x
        fc <- nb_fit(y ~ 1 + offset(ltb), dat)
        extra$lr_target <- if (fc$status == "ok" && is.finite(fc$ll)) sign(f1$cf[2, 1] - bnb) * sqrt(max(0, 2 * (f1$ll - fc$ll))) else NA_real_
      }
    } else status[c(7, 8, 18)] <- paste("NB fit", f1$status)
    fo <- nb_fit(y ~ x + offset(lo), dat); nbw["nbo"] <- fo$warns
    if (fo$status == "ok") setw(19, fo$cf[2, 1], fo$cf[2, 2]^2, Inf) else status[19] <- paste("NB fit", fo$status)
    if (isTRUE(s$brnb)) {
      fb <- nb_fit(y ~ x + offset(lt), dat, "brnb"); nbw["br"] <- fb$warns
      if (fb$status == "ok") setw(9, fb$cf[2, 1], fb$cf[2, 2]^2, Inf) else status[9] <- paste("brnb", fb$status)
    }
    lr <- log((Y1 / sum(d$cens[d$x == 1])) / (Y0 / sum(d$cens[d$x == 0])))
    mu <- ifelse(d$x == 1, Y1 / sum(d$cens[d$x == 1]), Y0 / sum(d$cens[d$x == 0])) * d$cens
    setw(10, lr, sum((d$y - mu)^2 / mu) / (n - 2) * (1 / Y1 + 1 / Y0), n - 2)
  } else status[c(7:10, 18, 19)] <- "arm with no events"
  if (!is.null(perm_seed)) assign(".Random.seed", perm_seed, envir = globalenv())
  P <- cbind(d$x, replicate(nperm, sample(d$x)))
  ps <- pois_stat(d$y, d$cens, P)
  stat[11] <- ps[1]; status[11] <- if (sum(d$y) == 0) "no events" else "ok"
  pperm <- c(up = mean(ps >= ps[1]), lo = mean(ps <= ps[1]))
  list(est = est, se = se, stat = stat, df = dfv, status = status, sets = sets, t0 = t0, tb = tb, pperm = pperm, extra = extra,
    diag = diag, bhat = bhat, ot = ot, nbw = nbw, beta = beta, bnb = bnb, bcr = bcr)
}

method_record <- function(r, rep_key, alpha = 0.05) {
  M <- length(method_names4)
  q <- ifelse(is.finite(r$df), qt(1 - alpha / 2, pmax(r$df, 1)), qnorm(1 - alpha / 2))
  zc <- qnorm(1 - alpha / 2) * c(1, sqrt((r$n - 1) / r$n))
  avail0 <- r$status == "ok" & !is.na(r$stat)
  rl <- avail0 & r$stat < -q; rh <- avail0 & r$stat > q
  rl[11] <- r$status[11] == "ok" && r$pperm["lo"] <= alpha / 2; rh[11] <- r$status[11] == "ok" && r$pperm["up"] <= alpha / 2
  rl[c(6, 17)] <- avail0[c(6, 17)] & r$stat[c(6, 17)] < -zc[1]; rh[c(6, 17)] <- avail0[c(6, 17)] & r$stat[c(6, 17)] > zc[1]
  target2 <- rep(r$beta, M); target2[c(7, 8, 9, 18)] <- r$bnb; target2[10] <- r$bcr; target2[11] <- if (abs(r$bcr) < 1e-12) 0 else NA_real_
  at <- function(k, b) {
    if (k %in% wald_ids) { if (!avail0[k]) return(if (r$status[k] == "not attempted") c(NA, NA) else c(0, NA)); tt <- (r$est[k] - b) / r$se[k]; return(c(1, as.numeric(abs(tt) > q[k]))) }
    if (k %in% c(6, 17)) { tb <- T_at_cache(r, b); if (!is.finite(tb)) return(c(0, NA)); return(c(1, as.numeric(abs(tb) > zc[if (k == 6) 1 else 2]))) }
    if (k %in% c(8, 11) && abs(b) < 1e-12) return(if (avail0[k] || (k == 11 && r$status[11] == "ok")) c(1, as.numeric(rl[k] | rh[k])) else c(0, NA))
    if (k == 8 && abs(b - r$bnb) < 1e-12) { v <- r$extra$lr_target; if (is.null(v) || !is.finite(v)) return(c(0, NA)); return(c(1, as.numeric(abs(v) > qnorm(1 - alpha / 2)))) }
    c(NA, NA)
  }
  rows <- lapply(seq_len(M), function(k) {
    t1 <- at(k, r$beta); t2 <- if (is.na(target2[k])) c(NA, NA) else at(k, target2[k])
    avail_t <- t1[1]
    rej_t <- if (isTRUE(avail_t == 1)) t1[2] else NA
    single <- k %in% wald_ids && avail0[k]
    sset <- if (k == 6) r$sets[[1]] else if (k == 17) r$sets[[2]] else NULL
    if (!is.null(sset)) single <- sset$status == "constructed" && identical(sset$type, "bounded") && !isTRUE(sset$near) && !isTRUE(sset$tail_conflict) &&
      nrow(sset$comps) == 1 && all(is.finite(sset$comps[1, c("lower", "upper")])) && sset$comps[1, "upper"] > sset$comps[1, "lower"]
    width <- if (k %in% wald_ids && avail0[k]) 2 * q[k] * r$se[k] else if (!is.null(sset) && single) sset$comps[1, "upper"] - sset$comps[1, "lower"] else NA_real_
    data.frame(rep = rep_key, method = k, status = r$status[k], est = r$est[k], se = r$se[k], stat = r$stat[k], df = r$df[k],
      avail_null = as.integer(avail0[k]), rej_lo_null = as.integer(rl[k]), rej_hi_null = as.integer(rh[k]),
      avail_truth = avail_t, rej_truth = rej_t, cover_truth = if (is.na(avail_t)) NA_integer_ else if (avail_t == 1) as.integer(rej_t == 0) else 0L,
      target2 = target2[k], avail_target2 = t2[1], rej_target2 = if (isTRUE(t2[1] == 1)) t2[2] else NA,
      single_bounded = as.integer(single), width = width, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

T_at_cache <- function(r, b) {
  if (abs(b) < 1e-14) return(r$t0)
  if (abs(b - r$beta) < 1e-14) return(r$tb)
  if (!is.null(r$d)) return(T_at(r$d, b))
  NA_real_
}

component_record <- function(r, rep_key) {
  out <- list()
  for (m in 1:2) {
    ss <- r$sets[[m]]
    base <- data.frame(rep = rep_key, method = c(6, 17)[m], status = ss$status, branch = ss$branch, type = ss$type,
      ncomp = ss$ncomp, lower_tail_accepted = ss$lower_tail_accepted, upper_tail_accepted = ss$upper_tail_accepted,
      zero_var_point = ss$zero_var_point, near = ss$near, tail_conflict = ss$tail_conflict, stringsAsFactors = FALSE)
    cm <- ss$comps
    if (is.null(cm) || !nrow(cm)) out[[m]] <- cbind(base, comp = NA_integer_, lower = NA_real_, upper = NA_real_, lower_closed = NA, upper_closed = NA)
    else out[[m]] <- cbind(base[rep(1, nrow(cm)), ], comp = seq_len(nrow(cm)), lower = cm[, "lower"], upper = cm[, "upper"], lower_closed = cm[, "lower_closed"], upper_closed = cm[, "upper_closed"])
  }
  do.call(rbind, out)
}

rep_record <- function(r, d, rep_key, seed_string) {
  data.frame(rep = rep_key, seed = seed_string, n1 = sum(d$x == 1), n0 = sum(d$x == 0), Y1 = sum(d$y[d$x == 1]), Y0 = sum(d$y[d$x == 0]),
    O1 = r$ot["O1"], O0 = r$ot["O0"], K = r$ot["K"], pts_with_events = sum(d$y > 0), bhat = r$bhat,
    lev_cap = r$diag["cap"], lev_neg = r$diag["neg"], lev_min = r$diag["hmin"], lev_max = r$diag["hmax"],
    nb_warn = r$nbw["nb"], nb0_warn = r$nbw["nb0"], nbo_warn = r$nbw["nbo"], br_warn = r$nbw["br"],
    lr_target = if (is.null(r$extra$lr_target)) NA_real_ else r$extra$lr_target, stringsAsFactors = FALSE, row.names = NULL)
}

run_rep4 <- function(s, rep_key, data_seed, perm_seed, make_data = sim_data2) {
  assign(".Random.seed", data_seed, envir = globalenv())
  d <- make_data(s)
  r <- analyse4(d, s, perm_seed = perm_seed)
  r$n <- d$n; r$d <- d
  list(methods = method_record(r, rep_key), comps = component_record(r, rep_key),
    reps = rep_record(r, d, rep_key, paste(data_seed, collapse = " ")))
}

gap_fast_enabled <- identical(Sys.getenv("GAP_FAST", "1"), "1")
if (gap_fast_enabled) source(here::here("R","fast.R"))
