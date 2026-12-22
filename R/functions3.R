source(here::here("R", "functions2.R"))

T2_fun <- function(d, b) {
  s <- score_grid(d, b)
  ifelse(s$V > 0, s$U^2 / s$V, NA_real_)
}

G_fun <- function(d, b, z) {
  s <- score_grid(d, b)
  s$U^2 - z^2 * s$V
}

score_roots <- function(d, z, step = 0.02, lim = 15, ext = 60, ext_step = 0.5, margin = 4, extra = numeric(0)) {
  bg <- sort(unique(c(seq(-ext, -lim, by = ext_step), seq(-lim, lim, by = step), seq(lim, ext, by = ext_step), extra[is.finite(extra) & abs(extra) < ext])))
  sg <- score_grid(d, bg)
  t2 <- ifelse(sg$V > 0, sg$U^2 / sg$V, NA_real_)
  g <- sg$U^2 - z^2 * sg$V
  nb <- length(bg)
  ext_pts <- numeric(0)
  near_pts <- numeric(0)
  near <- FALSE
  okv <- is.finite(t2)
  dd <- diff(t2)
  for (k in 2:(nb - 1)) {
    if (!all(okv[(k - 1):(k + 1)])) next
    if (sign(dd[k - 1]) != sign(dd[k]) || dd[k - 1] == 0 || dd[k] == 0) {
      lo <- bg[k - 1]; hi <- bg[k + 1]
      ismax <- dd[k - 1] >= 0 && dd[k] <= 0
      win <- t2[(k - 1):(k + 1)]
      mg <- margin * abs(win[1] - 2 * win[2] + win[3]) + 1e-9
      if (ismax && (max(win) >= z^2 || z^2 - max(win) > mg)) next
      if (!ismax && (min(win) <= z^2 || min(win) - z^2 > mg)) next
      o <- optimize(function(b) T2_fun(d, b), c(lo, hi), maximum = ismax, tol = 1e-12)
      bstar <- if (ismax) o$maximum else o$minimum
      ext_pts <- c(ext_pts, bstar)
      vstar <- if (ismax) o$objective else o$objective
      if (is.finite(vstar) && abs(sqrt(vstar) - z) < 1e-7) { near <- TRUE; near_pts <- c(near_pts, bstar) }
    }
  }
  pts <- sort(unique(c(bg, ext_pts)))
  gp <- G_fun(d, pts, z)
  roots <- numeric(0)
  for (k in seq_len(length(pts) - 1)) {
    if (!is.finite(gp[k]) || !is.finite(gp[k + 1])) next
    if (gp[k] == 0) roots <- c(roots, pts[k])
    else if (sign(gp[k]) != sign(gp[k + 1]) && gp[k + 1] != 0) roots <- c(roots, uniroot(function(b) G_fun(d, b, z), pts[c(k, k + 1)], tol = 1e-12)$root)
  }
  if (length(pts) && is.finite(gp[length(pts)]) && gp[length(pts)] == 0) roots <- c(roots, pts[length(pts)])
  list(roots = sort(unique(roots)), near = near, near_pts = near_pts, bmin = min(pts), bmax = max(pts))
}

score_set2 <- function(d, zs = qnorm(0.975)) {
  nt <- neff_tails(d)
  tl <- tail_limits(d)
  bhat <- tryCatch(uniroot(function(b) score_grid(d, b)$U, c(-30, 30), tol = 1e-12)$root, error = function(e) NA_real_)
  zero_var <- FALSE
  if (is.finite(bhat)) {
    sb <- score_grid(d, bhat)
    sc <- max(score_grid(d, bhat + c(-0.1, 0.1))$V)
    zero_var <- sc > 0 && sb$V <= 1e-12 * sc
  }
  lapply(zs, function(z) {
    rr <- score_roots(d, z, extra = if (is.finite(bhat)) bhat + c(-1e-6, 0, 1e-6) else numeric(0))
    r <- rr$roots
    if (zero_var) r <- r[abs(r - bhat) > 1e-6]
    edges <- c(rr$bmin, r, rr$bmax)
    mids <- (head(edges, -1) + tail(edges, -1)) / 2
    sm <- score_grid(d, mids)
    acc_mid <- sm$V > 0 & sm$U^2 <= z^2 * sm$V
    lo_acc <- is.finite(tl["lower"]) && abs(tl["lower"]) < z
    hi_acc <- is.finite(tl["upper"]) && abs(tl["upper"]) < z
    tail_eq <- any(abs(abs(tl[is.finite(tl)]) - z) < 1e-9)
    tail_conflict <- (acc_mid[1] != lo_acc) || (acc_mid[length(acc_mid)] != hi_acc)
    lowers <- c(); uppers <- c()
    for (k in seq_along(acc_mid)) if (acc_mid[k]) {
      a <- edges[k]; b <- edges[k + 1]
      if (k == 1 && lo_acc) a <- -Inf
      if (k == length(acc_mid) && hi_acc) b <- Inf
      if (length(uppers) && uppers[length(uppers)] == a) uppers[length(uppers)] <- b else { lowers <- c(lowers, a); uppers <- c(uppers, b) }
    }
    if (zero_var && length(lowers)) {
      k <- which(lowers < bhat & uppers > bhat)
      if (length(k)) { lw <- lowers; up <- uppers; lowers <- c(lw[seq_len(k - 1)], lw[k], bhat, lw[-seq_len(k)]); uppers <- c(up[seq_len(k - 1)], bhat, up[k], up[-seq_len(k)]) }
    }
    ncomp <- length(lowers)
    type <- if (ncomp == 0) "empty" else if (ncomp >= 2) "disconnected" else {
      if (is.infinite(lowers) && is.infinite(uppers)) "whole line" else if (is.infinite(lowers)) "open below" else if (is.infinite(uppers)) "open above" else "bounded"
    }
    list(type = type, ncomp = ncomp, lower = if (ncomp) min(lowers) else NA_real_, upper = if (ncomp) max(uppers) else NA_real_,
      comps = cbind(lower = lowers, upper = uppers), neff = nt, tails = tl, lower_tail_accepted = lo_acc, upper_tail_accepted = hi_acc,
      zero_var_point = zero_var, near = rr$near || tail_eq, tail_conflict = tail_conflict)
  })
}

score_set_fine <- function(d, z = qnorm(0.975), step = 1e-3, lim = 15) {
  bg <- seq(-lim, lim, by = step)
  acc <- logical(length(bg))
  for (s in split(seq_along(bg), ceiling(seq_along(bg) / 5000))) {
    sg <- score_grid(d, bg[s]); acc[s] <- sg$V > 0 & sg$U^2 <= z^2 * sg$V
  }
  nt <- neff_tails(d)
  lo_acc <- !is.na(nt["lower"]) && nt["lower"] < z^2
  hi_acc <- !is.na(nt["upper"]) && nt["upper"] < z^2
  ru <- rle(c(lo_acc, acc, hi_acc))
  sum(ru$values)
}

convex_set <- function(y1, y0, z = qnorm(0.975)) {
  a <- length(y1); cc <- length(y0); A <- sum(y1); B <- sum(y0); N <- A + B
  S <- sum((y1 - mean(y1))^2); V <- sum((y0 - mean(y0))^2)
  p0 <- A / N; q <- 1 / z^2
  Fp <- function(p) (1 - p)^2 / a + p^2 / cc + (S * (1 - p)^2 + V * p^2) / (A - N * p)^2
  gaps <- list()
  for (side in list(c(0, p0), c(p0, 1))) {
    o <- optimize(Fp, side, tol = 1e-14)
    if (o$objective < q) {
      f <- function(p) Fp(p) - q
      l <- if (f(side[1] + 1e-15) < 0) side[1] else uniroot(f, c(side[1] + 1e-15, o$minimum), tol = 1e-15)$root
      u <- if (f(side[2] - 1e-15) < 0) side[2] else uniroot(f, c(o$minimum, side[2] - 1e-15), tol = 1e-15)$root
      gaps[[length(gaps) + 1]] <- c(l, u)
    }
  }
  toR <- function(p) (cc * p) / (a * (1 - p))
  g <- do.call(rbind, gaps)
  if (is.null(g)) return(list(ncomp = 1, gaps_rr = NULL))
  list(ncomp = 1 + sum(g[, 1] > 0 & g[, 2] < 1), gaps_rr = cbind(toR(g[, 1]), toR(g[, 2])))
}

make_complete <- function(y1, y0) {
  y <- c(y1, y0); n <- length(y)
  x <- c(rep(1, length(y1)), rep(0, length(y0)))
  id <- rep(seq_len(n), y)
  t <- (seq_along(id) - 0.5) / length(id)
  list(x = x, cens = rep(1, n), y = y, id = id, t = t, n = n)
}

score_set_fun <- function(d, zs) score_set2(d, zs)
