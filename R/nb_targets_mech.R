glag_nodes <- function(N, alpha) {
  i <- 0:(N - 1); a <- 2 * i + alpha + 1; b <- sqrt((1:(N - 1)) * ((1:(N - 1)) + alpha))
  J <- diag(a); J[cbind(1:(N - 1), 2:N)] <- b; J[cbind(2:N, 1:(N - 1))] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}
gamma_frailty <- function(v, N = 96) {
  r <- 1 / v; q <- glag_nodes(N, r - 1)
  list(z = q$x / r, w = q$w)
}
nb_target_general <- function(arm1, arm0, w1 = 0.5) {
  ymax <- ncol(arm1$P) - 1; y <- 0:ymax
  rate <- function(a, phi) { mu <- as.vector(a$P %*% y)
    uniroot(function(l) sum(a$w * (mu - l * a$c) / (1 + phi * l * a$c)), c(1e-8, 1e3), tol = 1e-14)$root }
  dscore <- function(a, l, k) {
    lam <- l * a$c
    term <- outer(rep(1, length(a$c)), digamma(y + k) - digamma(k)) - log(1 + lam / k) + outer(lam, rep(1, length(y)), "-") %*% diag(1, length(y)) * 0
    m <- a$P %*% (digamma(y + k) - digamma(k)) - log(1 + lam / k) * rowSums(a$P) + (lam * rowSums(a$P) - a$P %*% y) / (lam + k)
    sum(a$w * m)
  }
  f <- function(k) w1 * dscore(arm1, rate(arm1, 1 / k), k) + (1 - w1) * dscore(arm0, rate(arm0, 1 / k), k)
  k <- uniroot(f, c(0.05, 20), tol = 1e-12)$root
  c(joint_nb = rate(arm1, 1 / k) / rate(arm0, 1 / k), dispersion = 1 / k, check_mass1 = sum(arm1$w * rowSums(arm1$P)), check_mass0 = sum(arm0$w * rowSums(arm0$P)))
}
follow_up <- function(q, N = 200) {
  gl <- gl_nodes(N)
  list(c = c(gl$x, 1), w = c(q * gl$w, 1 - q))
}
arm_base <- function(theta, m, s, v, q, ymax = 1500, N = 200) {
  fu <- follow_up(q, N)
  P <- t(vapply(fu$c, function(cc) dnbinom(0:ymax, size = 1 / v, mu = theta * m * cc^s), numeric(ymax + 1)))
  list(c = fu$c, w = fu$w, P = P)
}
arm_event_dependence <- function(theta, m, s, v, q, ymax = 3000, N = 200, NZ = 96) {
  fu <- follow_up(q, N); fz <- gamma_frailty(v, NZ)
  P <- matrix(0, length(fu$c), ymax + 1)
  for (zi in seq_along(fz$z)) {
    L <- fz$z[zi] * theta * m * fu$c^s
    j <- 0:(ymax - 1)
    pj <- outer(L, j, function(LL, jj) exp(-LL + jj * log(2) + pgamma(LL, jj + 1, log.p = TRUE)))
    P <- P + fz$w[zi] * cbind(exp(-L), pj)
  }
  list(c = fu$c, w = fu$w, P = P)
}
arm_terminal <- function(theta, m, s, v, q, h, ymax = 1500, N = 200, NZ = 96) {
  gl <- gl_nodes(N); fz <- gamma_frailty(v, NZ)
  cc <- c(gl$x, 1)
  W <- matrix(0, length(fz$z), length(cc))
  P <- matrix(0, length(cc), ymax + 1)
  for (zi in seq_along(fz$z)) {
    z <- fz$z[zi]
    dens <- (h * z * (1 - q * gl$x) + q) * exp(-h * z * gl$x)
    wc <- c(gl$w * dens, (1 - q) * exp(-h * z)) * fz$w[zi]
    pm <- t(vapply(cc, function(c1) dpois(0:ymax, z * theta * m * c1^s), numeric(ymax + 1)))
    P <- P + wc * pm
  }
  wsum <- rowSums(P)
  list(c = cc, w = wsum, P = P / wsum)
}
arm_refractory <- function(theta, m, s, v, q, delta, nstep = 20000, jmax = 60, NZ = 96, every = 20) {
  fz <- gamma_frailty(v, NZ); nz <- length(fz$z)
  h <- 1 / nstep; tt <- (0:nstep) * h; lag <- round(delta / h)
  stopifnot(abs(lag * h - delta) < 1e-12)
  Lam <- outer(fz$z * theta * m, tt^s)
  F <- array(0, c(nz, jmax)); hist <- array(0, c(lag + 1, nz, jmax))
  keep <- seq(1, nstep + 1, by = every)
  out <- array(0, c(length(keep), jmax))
  ki <- 1
  for (i in 1:(nstep + 1)) {
    if (i > 1) {
      dL <- Lam[, i] - Lam[, i - 1]
      e <- exp(-dL); g1 <- 1 - e; g2 <- ifelse(dL > 1e-12, 1 - g1 / dL, dL / 2)
      S0 <- if (i - 1 - lag >= 1) hist[((i - 2 - lag) %% (lag + 1)) + 1, , ] else array(0, c(nz, jmax))
      S1 <- if (i - lag >= 1) hist[((i - 1 - lag) %% (lag + 1)) + 1, , ] else array(0, c(nz, jmax))
      Fn <- F * e + S0[, c(1, 1:(jmax - 1))] * g1 + (S1[, c(1, 1:(jmax - 1))] - S0[, c(1, 1:(jmax - 1))]) * g2
      Fn[, 1] <- 1 - exp(-Lam[, i])
      Fn[, 2:jmax] <- F[, 2:jmax] * e + S0[, 1:(jmax - 1)] * g1 + (S1[, 1:(jmax - 1)] - S0[, 1:(jmax - 1)]) * g2
      F <- Fn
    }
    hist[((i - 1) %% (lag + 1)) + 1, , ] <- F
    if (ki <= length(keep) && i == keep[ki]) { out[ki, ] <- colSums(fz$w * F); ki <- ki + 1 }
  }
  cc <- tt[keep]
  wt <- rep(1, length(cc)); wt[c(1, length(cc))] <- 0.5; wt <- wt * (cc[2] - cc[1]) * q
  wt[length(cc)] <- wt[length(cc)] + (1 - q)
  P <- cbind(1 - out[, 1], out[, -jmax] - out[, -1], out[, jmax])
  list(c = cc[-1], w = wt[-1], P = P[-1, ])
}
