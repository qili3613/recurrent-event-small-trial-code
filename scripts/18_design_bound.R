z <- qnorm(0.975)
pi_y <- function(M, m, v = 1.5, s = 1.5, q = 0.3) {
  gl <- statmod_free_gl(64)
  y <- 0:M
  p1 <- dnbinom(y, size = 1 / v, mu = m)
  pu <- rowSums(matrix(sapply(seq_along(gl$x), function(k) gl$w[k] * dnbinom(y, size = 1 / v, mu = m * gl$x[k]^s)), nrow = length(y)))
  (1 - q) * p1 + q * pu
}
statmod_free_gl <- function(N) {
  i <- 1:(N - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, N, N); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = (e$values + 1) / 2, w = e$vectors[1, ]^2)
}
arm_flag <- function(ng, py, zc) {
  M <- length(py) - 1
  Bcap <- ceiling(M^2 / zc^2) + 1
  f <- matrix(0, M + 1, Bcap + 1); f[1, 1] <- 1
  for (j in seq_len(ng)) {
    g <- matrix(0, M + 1, Bcap + 1)
    for (y in 0:M) {
      if (py[y + 1] < 1e-300) next
      ra <- 1:(M + 1 - y)
      cols <- pmin(0:Bcap + y^2, Bcap) + 1
      src <- f[ra, , drop = FALSE] * py[y + 1]
      for (cc in unique(cols)) {
        k <- which(cols == cc)
        g[ra + y, cc] <- g[ra + y, cc] + if (length(k) == 1) src[, k] else rowSums(src[, k, drop = FALSE])
      }
    }
    f <- g
  }
  a <- 0:M; b <- 0:Bcap
  ok <- outer(a, b, function(a, b) a >= 1 & a^2 < zc^2 * b)
  c(p = sum(f[ok]), omitted = 1 - sum(f))
}
if (Sys.getenv("SKIP_DP") != "1") {
cat("Design-stage upper bound on P(nonempty bounded score set), null, 30% dropout, variance 1.5\n")
for (cfg in list(c(16, 2, 100), c(20, 2, 100), c(30, 2, 100), c(40, 2, 100), c(16, 8, 160), c(20, 8, 160))) {
  n <- cfg[1]; m <- cfg[2]; M <- cfg[3]
  py <- pi_y(M, m)
  for (meth in c(6, 17)) {
    zc <- if (meth == 6) z else z * sqrt((n - 1) / n)
    r <- arm_flag(n / 2, py, zc)
    ub <- min(1, (1 - r["p"])^2 + 2 * 0.3^(n / 2))
    cat(sprintf("n %d m %d method %d  p_g(M) %.8f  bound %.6f%%  omitted mass %.2e\n", n, m, meth, r["p"], 100 * ub, r["omitted"]))
  }
}
}
cat("\nSparse 3:1 cell (n 20: 15 versus 5, m 0.5) structural availability limits\n")
pz <- pi_y(0, 0.5)[1]
cat(sprintf("  P(patient has zero events) %.6f\n", pz))
cat(sprintf("  P(positive total in both arms) %.6f\n", (1 - pz^15) * (1 - pz^5)))
p2 <- function(ng) 1 - pbinom(1, ng, 1 - pz)
cat(sprintf("  P(at least 2 event-positive patients in each arm) %.6f\n", p2(15) * p2(5)))
cat("\nJoint NB population targets (common dispersion), m 8, variance 1.5\n")
gl <- statmod_free_gl(128)
target <- function(theta, s, q1, q0, m = 8, v = 1.5) {
  y <- 0:900
  law <- function(q) list(c = c(1, gl$x), w = c(1 - q, q * gl$w))
  mu_g <- function(g, cc) theta^g * m * cc^s
  arm_l <- function(g, q, phi) {
    L <- law(q)
    uniroot(function(l) sum(L$w * (mu_g(g, L$c) - l * L$c) / (1 + phi * l * L$c)), c(1e-6, 100), tol = 1e-14)$root
  }
  dscore <- function(g, q, l, k) {
    L <- law(q); tot <- 0
    for (i in seq_along(L$c)) {
      mu <- mu_g(g, L$c[i]); lam <- l * L$c[i]
      py <- dnbinom(y, size = 1 / v, mu = mu)
      tot <- tot + L$w[i] * sum(py * (digamma(y + k) - digamma(k) - log(1 + lam / k) + (lam - y) / (lam + k)))
    }
    tot
  }
  f <- function(k) { phi <- 1 / k; l1 <- arm_l(1, q1, phi); l0 <- arm_l(0, q0, phi); dscore(1, q1, l1, k) + dscore(0, q0, l0, k) }
  k <- uniroot(f, c(0.2, 3), tol = 1e-12)$root
  phi <- 1 / k; l1 <- arm_l(1, q1, phi); l0 <- arm_l(0, q0, phi)
  EC <- function(q, s) 1 - q * s / (s + 1)
  crude <- theta * (EC(q1, s) / (1 - q1 / 2)) / (EC(q0, s) / (1 - q0 / 2))
  c(crude = crude, joint_nb = l1 / l0, dispersion = phi, l0 = l0, l1 = l1)
}
for (cfg in list(c(1, 1.5, 0.5, 0.1), c(0.5, 1.5, 0.5, 0.1), c(0.5, 1.5, 0.3, 0.3), c(1, 1, 0.5, 0.1))) {
  r <- target(cfg[1], cfg[2], cfg[3], cfg[4])
  cat(sprintf("  theta %.1f s %.1f q1 %.1f q0 %.1f | crude %.8f joint NB %.8f dispersion %.8f\n", cfg[1], cfg[2], cfg[3], cfg[4], r["crude"], r["joint_nb"], r["dispersion"]))
}
cat(sprintf("\nConditional ratio that makes the crude ratio 1 under 50%% versus 10%% dropout: %.10f\n", 1 / 0.9432624113475))
