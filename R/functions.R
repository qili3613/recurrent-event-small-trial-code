sim_data <- function(n, alloc = 1, mu = 2, shape = 1.5, nu1 = 1.5, nu0 = 1.5, rr = 1, drop = 0.3, frailty = "gamma") {
  n1 <- round(n * alloc / (1 + alloc))
  x <- c(rep(1, n1), rep(0, n - n1))
  nu <- ifelse(x == 1, nu1, nu0)
  z <- if (frailty == "gamma") rgamma(n, shape = 1 / nu, rate = 1 / nu) else exp(rnorm(n, -log(1 + nu) / 2, sqrt(log(1 + nu))))
  cens <- ifelse(runif(n) < drop, runif(n), 1)
  y <- rpois(n, z * mu * rr^x * cens^shape)
  id <- rep(seq_len(n), y)
  list(x = x, cens = cens, y = y, id = id, t = cens[id] * runif(length(id))^(1 / shape), n = n)
}

ag_parts <- function(b, d, resid = TRUE) {
  x <- d$x
  xe <- x[d$id]
  c0 <- sort(d$cens[x == 0])
  c1 <- sort(d$cens[x == 1])
  r0 <- length(c0) - findInterval(d$t, c0, left.open = TRUE)
  r1 <- length(c1) - findInterval(d$t, c1, left.open = TRUE)
  e <- exp(b)
  s0 <- r0 + r1 * e
  p <- r1 * e / s0
  out <- list(U = sum(xe - p), I = sum(p * (1 - p)))
  if (resid) {
    o <- order(d$t)
    ps <- p[o]
    s0s <- s0[o]
    a1 <- c(0, cumsum(e * (1 - ps) / s0s))
    a0 <- c(0, cumsum(-ps / s0s))
    j <- findInterval(d$cens, d$t[o]) + 1
    own <- numeric(d$n)
    if (length(d$id)) {
      s <- rowsum(xe - p, d$id, reorder = TRUE)
      own[as.integer(rownames(s))] <- s[, 1]
    }
    out$W <- own - ifelse(x == 1, a1[j], a0[j])
  }
  out
}

ag_fit <- function(d, start = 0) {
  if (sum(d$y[d$x == 1]) == 0 || sum(d$y[d$x == 0]) == 0) return(NA_real_)
  b <- start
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

drop_one <- function(d, i) {
  keep <- d$id != i
  idn <- d$id[keep]
  list(x = d$x[-i], cens = d$cens[-i], y = d$y[-i], id = idn - (idn > i), t = d$t[keep], n = d$n - 1)
}

score_ci <- function(d, bhat, se, crit) {
  f <- function(b) {
    a <- ag_parts(b, d)
    a$U / sqrt(sum(a$W^2))
  }
  side <- function(dir) {
    target <- -dir * crit
    lo <- bhat
    for (k in c(1, 2, 4, 8, 16, 32)) {
      hi <- bhat + dir * k * se
      if ((f(hi) - target) * (f(lo) - target) <= 0) return(uniroot(function(b) f(b) - target, sort(c(lo, hi)), tol = 1e-8)$root)
      lo <- hi
    }
    dir * Inf
  }
  c(side(-1), side(1))
}

pois_stat <- function(y, tt, P) {
  Y1 <- crossprod(P, y)[, 1]
  T1 <- crossprod(P, tt)[, 1]
  Y0 <- sum(y) - Y1
  T0 <- sum(tt) - T1
  q1 <- crossprod(P, cbind(y^2, y * tt, tt^2))
  q0 <- matrix(colSums(cbind(y^2, y * tt, tt^2)), nrow(q1), 3, byrow = TRUE) - q1
  r1 <- Y1 / T1
  r0 <- Y0 / T0
  v1 <- (q1[, 1] - 2 * r1 * q1[, 2] + r1^2 * q1[, 3]) / Y1^2
  v0 <- (q0[, 1] - 2 * r0 * q0[, 2] + r0^2 * q0[, 3]) / Y0^2
  s <- log(r1 / r0) / sqrt(v1 + v0)
  s[is.nan(s)] <- 0
  s[Y1 == 0] <- -Inf
  s[Y0 == 0] <- Inf
  s[Y1 == 0 & Y0 == 0] <- 0
  s
}

nb_safe <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) NULL)

method_names <- c("LWYY robust Wald (z)", "LWYY robust Wald, n/(n-2) and t", "LWYY Mancl-DeRouen (t)", "LWYY Kauermann-Carroll (t)", "LWYY jackknife (t)", "LWYY robust score", "NB Wald", "NB likelihood ratio", "Bias-reduced NB Wald", "Quasi-Poisson (t)", "Studentised permutation")

analyse <- function(d, nperm = 1000, alpha = 0.05) {
  n <- d$n
  df <- n - 2
  zc <- qnorm(1 - alpha / 2)
  tc <- qt(1 - alpha / 2, df)
  res <- matrix(NA_real_, length(method_names), 4, dimnames = list(method_names, c("est", "lower", "upper", "stat")))
  bhat <- ag_fit(d)
  if (is.finite(bhat)) {
    a <- ag_parts(bhat, d)
    h <- 1e-5
    dW <- (ag_parts(bhat + h, d)$W - ag_parts(bhat - h, d)$W) / (2 * h)
    H <- pmin(-dW / a$I, 0.99)
    v <- sum(a$W^2) / a$I^2
    vs <- c(v, v * n / df, sum((a$W / (1 - H))^2) / a$I^2, sum(a$W^2 / (1 - H)) / a$I^2)
    cr <- c(zc, tc, tc, tc)
    for (k in 1:4) res[k, ] <- c(bhat, bhat - cr[k] * sqrt(vs[k]), bhat + cr[k] * sqrt(vs[k]), bhat / sqrt(vs[k]))
    bj <- vapply(seq_len(n), function(i) ag_fit(drop_one(d, i), start = bhat), numeric(1))
    if (all(is.finite(bj))) {
      vj <- (n - 1) / n * sum((bj - mean(bj))^2)
      res[5, ] <- c(bhat, bhat - tc * sqrt(vj), bhat + tc * sqrt(vj), bhat / sqrt(vj))
    }
    ci <- score_ci(d, bhat, sqrt(v), zc)
    res[6, 1:3] <- c(bhat, ci)
  }
  a0 <- ag_parts(0, d)
  res[6, 4] <- a0$U / sqrt(sum(a0$W^2))
  dat <- data.frame(y = d$y, x = d$x, lt = log(d$cens))
  f1 <- nb_safe(MASS::glm.nb(y ~ x + offset(lt), data = dat))
  f0 <- nb_safe(MASS::glm.nb(y ~ 1 + offset(lt), data = dat))
  if (!is.null(f1) && sum(d$y[d$x == 1]) > 0 && sum(d$y[d$x == 0]) > 0) {
    cf <- summary(f1)$coefficients[2, 1:2]
    res[7, ] <- c(cf[1], cf[1] - zc * cf[2], cf[1] + zc * cf[2], cf[1] / cf[2])
    if (!is.null(f0)) res[8, c(1, 4)] <- c(cf[1], sign(cf[1]) * sqrt(max(0, 2 * (as.numeric(logLik(f1)) - as.numeric(logLik(f0))))))
  }
  fb <- nb_safe(brglm2::brnb(y ~ x + offset(lt), data = dat, type = "AS_mean"))
  if (!is.null(fb)) {
    cb <- summary(fb)$coefficients[2, 1:2]
    if (all(is.finite(cb))) res[9, ] <- c(cb[1], cb[1] - zc * cb[2], cb[1] + zc * cb[2], cb[1] / cb[2])
  }
  Y1 <- sum(d$y[d$x == 1])
  Y0 <- sum(d$y[d$x == 0])
  if (Y1 > 0 && Y0 > 0) {
    lr <- log((Y1 / sum(d$cens[d$x == 1])) / (Y0 / sum(d$cens[d$x == 0])))
    mu <- ifelse(d$x == 1, Y1 / sum(d$cens[d$x == 1]), Y0 / sum(d$cens[d$x == 0])) * d$cens
    phi <- sum((d$y - mu)^2 / mu) / df
    se <- sqrt(phi * (1 / Y1 + 1 / Y0))
    res[10, ] <- c(lr, lr - tc * se, lr + tc * se, lr / se)
  }
  P <- cbind(d$x, replicate(nperm, sample(d$x)))
  s <- pois_stat(d$y, d$cens, P)
  res[11, c(1, 4)] <- c(NA, s[1])
  pv <- c(mean(s >= s[1]), mean(s <= s[1]))
  list(res = res, perm_p = pv)
}

summarise_rep <- function(out, beta, alpha = 0.05, df) {
  r <- out$res
  st <- r[, "stat"]
  ref <- c("z", "t", "t", "t", "t", "z", "z", "z", "z", "t", "p")
  q <- ifelse(ref == "t", qt(1 - alpha / 2, df), qnorm(1 - alpha / 2))
  lo <- ifelse(is.finite(st), st < -q, FALSE)
  hi <- ifelse(is.finite(st), st > q, FALSE)
  lo[is.infinite(st)] <- st[is.infinite(st)] < 0
  hi[is.infinite(st)] <- st[is.infinite(st)] > 0
  lo[11] <- out$perm_p[2] <= alpha / 2
  hi[11] <- out$perm_p[1] <= alpha / 2
  cov <- r[, "lower"] <= beta & r[, "upper"] >= beta
  cbind(rej = lo | hi, rej_lo = lo, rej_hi = hi, avail = !is.na(st), cover = cov, miss_lo = r[, "upper"] < beta, miss_hi = r[, "lower"] > beta, width = r[, "upper"] - r[, "lower"], est = r[, "est"])
}
