suppressPackageStartupMessages(library(gmp))

ref_events <- function(d) {
  ev <- lapply(seq_along(d$t), function(j) {
    risk <- d$cens >= d$t[j]
    list(et = which(risk & d$x == 1), ct = which(risk & d$x == 0), owner = d$id[j])
  })
  Filter(function(e) length(e$et) > 0 && length(e$ct) > 0, ev)
}

ref_score <- function(d, bs) {
  ev <- ref_events(d)
  W <- matrix(0, d$n, length(bs)); U <- numeric(length(bs))
  for (e in ev) {
    a <- length(e$et); cc <- length(e$ct)
    le <- log(a) - log(cc) + bs
    p <- plogis(le); q <- plogis(-le)
    for (i in e$et) W[i, ] <- W[i, ] + q * ((i == e$owner) - p / a)
    for (i in e$ct) W[i, ] <- W[i, ] - p * ((i == e$owner) - q / cc)
    U <- U + if (d$x[e$owner] == 1) q else -p
  }
  V <- colSums(W^2)
  list(U = U, V = V, T = ifelse(V > 0, U / sqrt(V), NA_real_))
}

pq_add <- function(a, b) { n <- max(length(a), length(b)); out <- as.bigq(rep(0, n)); if (length(a)) out[seq_along(a)] <- out[seq_along(a)] + a; if (length(b)) out[seq_along(b)] <- out[seq_along(b)] + b; out }
pq_mul <- function(a, b) { out <- as.bigq(rep(0, length(a) + length(b) - 1)); for (i in seq_along(a)) out[i:(i + length(b) - 1)] <- out[i:(i + length(b) - 1)] + a[i] * b; out }
pq_scale <- function(a, s) a * s
pq_trim <- function(a) { while (length(a) > 1 && a[length(a)] == 0) a <- a[-length(a)]; a }
pq_deriv <- function(a) if (length(a) <= 1) as.bigq(0) else a[-1] * as.bigq(seq_len(length(a) - 1))
pq_eval_sign <- function(a, x) { v <- as.bigq(0); for (k in rev(seq_along(a))) v <- v * x + a[k]; sign(as.numeric(sign(v))) }
pq_rem <- function(a, b) {
  a <- pq_trim(a); b <- pq_trim(b)
  while (length(a) >= length(b) && !(length(a) == 1 && a[1] == 0)) {
    k <- length(a) - length(b)
    f <- a[length(a)] / b[length(b)]
    sh <- c(as.bigq(rep(0, k)), b * f)
    a <- pq_trim(a - sh)
    if (length(a) < length(b)) break
  }
  a
}
sturm_count_pos <- function(p) {
  p <- pq_trim(p)
  if (length(p) <= 1) return(0L)
  seq_p <- list(p, pq_trim(pq_deriv(p)))
  repeat {
    r <- pq_rem(seq_p[[length(seq_p) - 1]], seq_p[[length(seq_p)]])
    if (length(r) == 1 && r[1] == 0) break
    seq_p[[length(seq_p) + 1]] <- -r
    if (length(r) == 1) break
  }
  sgn_changes <- function(signs) { s <- signs[signs != 0]; sum(diff(s) != 0) }
  atInf <- sapply(seq_p, function(q) { q <- pq_trim(q); as.numeric(sign(q[length(q)])) })
  eps <- as.bigq(1, 10^30)
  atEps <- sapply(seq_p, function(q) pq_eval_sign(q, eps))
  as.integer(sgn_changes(atEps) - sgn_changes(atInf))
}

ref_poly <- function(d, z2) {
  ev <- ref_events(d)
  if (!length(ev)) return(NULL)
  rat <- sapply(ev, function(e) paste(as.character(as.bigq(length(e$et), length(e$ct)))))
  cls <- unique(rat)
  CA <- lapply(cls, function(k) { q <- as.bigq(k); list(C = as.bigq(denominator(q)), A = as.bigq(numerator(q))) })
  lin <- lapply(CA, function(ca) c(ca$C, ca$A))
  sq <- lapply(lin, function(l) pq_mul(l, l))
  P <- rep(list(as.bigq(0)), d$n)
  for (j in seq_along(ev)) {
    e <- ev[[j]]; a <- length(e$et); cc <- length(e$ct); k <- match(rat[j], cls)
    others <- as.bigq(1)
    for (kk in seq_along(cls)) if (kk != k) others <- pq_mul(others, sq[[kk]])
    sc <- (CA[[k]]$C / as.bigq(cc))^2
    for (i in e$et) { di <- as.integer(i == e$owner); num <- c(as.bigq(cc * di * cc), as.bigq(cc * (di * a - 1))); P[[i]] <- pq_add(P[[i]], pq_mul(num, others) * sc) }
    for (i in e$ct) { di <- as.integer(i == e$owner); num <- c(as.bigq(0), as.bigq(-a * (di * cc - 1)), as.bigq(-a * di * a)); P[[i]] <- pq_add(P[[i]], pq_mul(num, others) * sc) }
  }
  L <- as.bigq(0); Ps <- as.bigq(0)
  for (i in seq_len(d$n)) { L <- pq_add(L, pq_mul(P[[i]], P[[i]])); Ps <- pq_add(Ps, P[[i]]) }
  h <- 1 / as.bigq(z2)
  list(J = pq_trim(pq_add(L, -h * pq_mul(Ps, Ps))), L = pq_trim(L), K = length(cls))
}

ref_audit <- function(d, ss, z) {
  rp <- ref_poly(d, z^2)
  if (is.null(rp)) return(list(ok = ss$status == "unavailable", reason = "no overlap"))
  nroots <- sturm_count_pos(rp$J)
  cm <- ss$comps
  if (ss$status != "constructed") return(list(ok = FALSE, reason = paste("production status", ss$status), K = rp$K, nroots = nroots))
  bnd <- if (is.null(cm) || !nrow(cm)) numeric(0) else sort(unique(c(cm[, "lower"], cm[, "upper"])))
  bnd <- bnd[is.finite(bnd)]
  zv_pt <- if (isTRUE(ss$zero_var_point)) ss$bhat else numeric(0)
  allb <- sort(unique(c(bnd, zv_pt)))
  acc_at <- function(b) {
    x <- as.bigq(exp(b))
    pq_eval_sign(rp$J, x) >= 0 && pq_eval_sign(rp$L, x) > 0
  }
  edges <- c(-40, allb, 40)
  mids <- (head(edges, -1) + tail(edges, -1)) / 2
  prod_acc <- vapply(mids, function(b) in_set(ss, b), logical(1))
  ref_acc <- vapply(mids, acc_at, logical(1))
  j0 <- pq_trim(rp$J)
  k0 <- which(as.numeric(sign(j0)) != 0)[1]
  lo_ref <- as.numeric(sign(j0[k0])) >= 0
  hi_ref <- as.numeric(sign(j0[length(j0)])) >= 0
  ok <- all(prod_acc == ref_acc) && length(allb) <= nroots && (isTRUE(ss$lower_tail_accepted) == lo_ref) && (isTRUE(ss$upper_tail_accepted) == hi_ref)
  list(ok = ok, needs_diagnosis = nroots > length(allb), K = rp$K, nroots = nroots, nbound = length(allb), mids_agree = all(prod_acc == ref_acc), tails_agree = (isTRUE(ss$lower_tail_accepted) == lo_ref) && (isTRUE(ss$upper_tail_accepted) == hi_ref))
}
