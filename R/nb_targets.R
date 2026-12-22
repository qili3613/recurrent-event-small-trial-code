gl_nodes <- function(N) {
  i <- 1:(N - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, N, N); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = (e$values + 1) / 2, w = e$vectors[1, ]^2)
}

nb_joint_target <- function(theta, m, s, v1, v0, q1, q0, w1 = 0.5, N = 128, ymax = 2000) {
  gl <- gl_nodes(N)
  y <- 0:ymax
  law <- function(q) list(c = c(1, gl$x), w = c(1 - q, q * gl$w))
  arm <- list(list(g = 1, v = v1, q = q1, w = w1), list(g = 0, v = v0, q = q0, w = 1 - w1))
  rate <- function(a, phi) {
    L <- law(a$q); mu <- theta^a$g * m * L$c^s
    uniroot(function(l) sum(L$w * (mu - l * L$c) / (1 + phi * l * L$c)), c(1e-8, 1e3), tol = 1e-14)$root
  }
  dscore <- function(a, l, k) {
    L <- law(a$q); tot <- 0
    for (i in seq_along(L$c)) {
      if (L$w[i] == 0) next
      mu <- theta^a$g * m * L$c[i]^s; lam <- l * L$c[i]
      py <- dnbinom(y, size = 1 / a$v, mu = mu)
      tot <- tot + L$w[i] * sum(py * (digamma(y + k) - digamma(k) - log(1 + lam / k) + (lam - y) / (lam + k)))
    }
    tot
  }
  f <- function(k) sum(vapply(arm, function(a) a$w * dscore(a, rate(a, 1 / k), k), numeric(1)))
  k <- uniroot(f, c(0.05, 20), tol = 1e-12)$root
  l1 <- rate(arm[[1]], 1 / k); l0 <- rate(arm[[2]], 1 / k)
  c(joint_nb = l1 / l0, dispersion = 1 / k)
}
