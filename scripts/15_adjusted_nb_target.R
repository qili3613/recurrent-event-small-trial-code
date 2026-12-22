gl <- function(n) {
  b <- seq_len(n - 1) / sqrt(4 * seq_len(n - 1)^2 - 1)
  e <- eigen(diag(0, n) + rbind(cbind(0, diag(b, n - 1)), 0) + t(rbind(cbind(0, diag(b, n - 1)), 0)), symmetric = TRUE)
  list(x = (e$values + 1) / 2, w = 2 * e$vectors[1, ]^2 / 2)
}
adjusted_target <- function(theta = 0.5, m = 8, v = 1.5, drop = 0.3, s = 1.5, bmax = 400, ymax = 1500, nc = 40) {
  k0 <- 1 / v
  q <- gl(nc)
  tt <- c(q$x, 1); wt <- c(drop * q$w, 1 - drop)
  b <- 0:bmax; wb <- dnbinom(b, size = k0, mu = m)
  g <- expand.grid(t = seq_along(tt), b = seq_along(b), x = 0:1)
  w <- 0.5 * wb[g$b] * wt[g$t]
  C <- tt[g$t]; B <- b[g$b]; X <- g$x
  mu <- m * theta^X * C^s * (B + k0) / (m + k0)
  size <- k0 + B
  j <- 0:ymax
  A <- numeric(length(j))
  for (i in seq_along(w)) A <- A + w[i] * pnbinom(j, size = size[i], mu = mu[i], lower.tail = FALSE)
  lb <- log(B + 0.5)
  est <- function(p) {
    k <- exp(p[4]); l <- C * exp(p[1] + p[2] * X + p[3] * lb)
    r <- w * (mu - l) / (1 + l / k)
    c(sum(r), sum(r * X), sum(r * lb), sum(A / (k + j)) - sum(w * (log1p(l / k) + (mu - l) / (l + k))))
  }
  p <- c(0, log(theta), 1, log(1.5))
  for (it in 1:100) {
    f <- est(p)
    J <- sapply(1:4, function(a) { h <- 1e-6; pp <- p; pp[a] <- pp[a] + h; (est(pp) - f) / h })
    p <- p - solve(J, f)
    if (max(abs(f)) < 1e-12) break
  }
  c(rate_ratio = exp(p[2]), dispersion = exp(-p[4]), max_score = max(abs(est(p))), tail_b = pnbinom(bmax, k0, mu = m, lower.tail = FALSE), tail_y = A[length(A)])
}
r1 <- adjusted_target()
r2 <- adjusted_target(bmax = 550, ymax = 2000, nc = 60)
print(rbind(r1, r2), digits = 10)
