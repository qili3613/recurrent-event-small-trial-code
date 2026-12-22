source(here::here("R", "functions.R"))

draw_frailty <- function(n, nu, type) {
  out <- rep(1, n)
  for (v in unique(nu)) {
    k <- which(nu == v)
    if (v <= 0 || type == "none") next
    out[k] <- switch(type,
      gamma = rgamma(length(k), shape = 1 / v, rate = 1 / v),
      lognormal = exp(rnorm(length(k), -log(1 + v) / 2, sqrt(log(1 + v)))),
      twopoint = {
        lo <- 0.2
        pi_hi <- (1 - lo)^2 / ((1 - lo)^2 + v)
        hi <- lo + (1 - lo) / pi_hi
        ifelse(runif(length(k)) < pi_hi, hi, lo)
      })
  }
  out
}

sim_data2 <- function(s) {
  n <- s$n
  n1 <- round(n * s$ptrt)
  x <- c(rep(1, n1), rep(0, n - n1))
  z <- draw_frailty(n, ifelse(x == 1, s$nu1, s$nu0), s$frailty)
  pdrop <- ifelse(x == 1, s$drop1, s$drop0)
  dtime <- if (s$droptype == "early") runif(n)^2 else runif(n)
  cens <- ifelse(runif(n) < pdrop, dtime, 1)
  if (s$entry == "staggered") cens <- pmin(cens, runif(n, 0.5, 1))
  if (s$death > 0) cens <- pmin(cens, rexp(n, s$death * z))
  rate <- z * s$mu * s$rr^x
  if (s$kappa == 0 && s$delta == 0) {
    y <- rpois(n, rate * cens^s$shape)
    id <- rep(seq_len(n), y)
    tt <- cens[id] * runif(length(id))^(1 / s$shape)
  } else {
    id <- integer(0); tt <- numeric(0)
    cur <- rep(0, n); k <- rep(0, n); alive <- rep(TRUE, n)
    while (any(alive)) {
      st <- ifelse(k > 0, cur + s$delta, 0)
      alive <- alive & st < cens
      if (!any(alive)) break
      target <- st^s$shape + rexp(n) / (rate * (1 + s$kappa * (k > 0)))
      nxt <- target^(1 / s$shape)
      hit <- alive & nxt <= cens
      id <- c(id, which(hit)); tt <- c(tt, nxt[hit])
      cur[hit] <- nxt[hit]; k[hit] <- k[hit] + 1
      alive <- hit
    }
    y <- tabulate(id, n)
  }
  list(x = x, cens = cens, y = as.numeric(y), id = id, t = tt, n = n)
}

score_grid <- function(d, bgrid) {
  ne <- length(d$t)
  if (ne == 0) return(list(U = rep(0, length(bgrid)), V = rep(0, length(bgrid))))
  o <- order(d$t)
  te <- d$t[o]; ide <- d$id[o]; xe <- d$x[ide]
  c0 <- sort(d$cens[d$x == 0]); c1 <- sort(d$cens[d$x == 1])
  r0 <- length(c0) - findInterval(te, c0, left.open = TRUE)
  r1 <- length(c1) - findInterval(te, c1, left.open = TRUE)
  e <- exp(bgrid)
  S0 <- outer(r0, rep(1, length(e))) + outer(r1, e)
  P <- outer(r1, e) / S0
  Q <- outer(r0, rep(1, length(e))) / S0
  XP <- Q * xe - P * (1 - xe)
  U <- colSums(XP)
  own <- rowsum(XP, ide, reorder = TRUE)
  ownfull <- matrix(0, d$n, length(e))
  ownfull[as.integer(rownames(own)), ] <- own
  A1 <- rbind(0, apply(outer(rep(1, ne), e) * Q / S0, 2, cumsum))
  A0 <- rbind(0, apply(-P / S0, 2, cumsum))
  j <- findInterval(d$cens, te) + 1
  comp <- matrix(0, d$n, length(e))
  i1 <- d$x == 1
  comp[i1, ] <- A1[j[i1], , drop = FALSE]
  comp[!i1, ] <- A0[j[!i1], , drop = FALSE]
  W <- ownfull - comp
  list(U = U, V = colSums(W^2))
}

neff_tails <- function(d) {
  o <- order(d$t)
  te <- d$t[o]; ide <- d$id[o]
  c0 <- sort(d$cens[d$x == 0]); c1 <- sort(d$cens[d$x == 1])
  r0 <- length(c0) - findInterval(te, c0, left.open = TRUE)
  r1 <- length(c1) - findInterval(te, c1, left.open = TRUE)
  ov <- r0 > 0 & r1 > 0
  y1 <- tabulate(ide[ov & d$x[ide] == 1], d$n)[d$x == 1]
  y0 <- tabulate(ide[ov & d$x[ide] == 0], d$n)[d$x == 0]
  f <- function(y) if (sum(y) == 0) NA_real_ else sum(y)^2 / sum(y^2)
  c(lower = f(y1), upper = f(y0))
}

boundary_tail <- function(d, side) {
  o <- order(d$t)
  te <- d$t[o]; ide <- d$id[o]; xe <- d$x[ide]
  if (side == "upper") { xr <- 1 - d$x; xe <- 1 - xe } else xr <- d$x
  cc <- sort(d$cens[xr == 0]); ca <- sort(d$cens[xr == 1])
  rc <- length(cc) - findInterval(te, cc, left.open = TRUE)
  ra <- length(ca) - findInterval(te, ca, left.open = TRUE)
  ov <- rc > 0 & ra > 0
  if (!any(ov)) return(NA_real_)
  if (any(ov & xe == 1)) {
    y <- tabulate(ide[ov & xe == 1], d$n)[xr == 1]
    lim <- sum(y) / sqrt(sum(y^2))
  } else {
    sj <- ra[ov] / rc[ov]
    v <- numeric(d$n)
    for (k in which(ov)) {
      atrisk <- d$cens >= te[k]
      v[atrisk & xr == 1] <- v[atrisk & xr == 1] - 1 / rc[k]
      dk <- as.numeric(seq_len(d$n) == ide[k])
      ctl <- atrisk & xr == 0
      v[ctl] <- v[ctl] - (ra[k] / rc[k]) * (dk[ctl] - 1 / rc[k])
    }
    lim <- -sum(sj) / sqrt(sum(v^2))
  }
  if (side == "upper") -lim else lim
}

tail_limits <- function(d) c(lower = boundary_tail(d, "lower"), upper = boundary_tail(d, "upper"))

score_set <- function(d, zs = qnorm(0.975), step = 0.02, lim = 10) {
  bg <- seq(-lim, lim, by = step)
  sg <- score_grid(d, bg)
  ok <- sg$V > 0
  nt <- neff_tails(d)
  lapply(zs, function(z) {
    acc <- ifelse(ok, sg$U^2 <= z^2 * sg$V, FALSE)
    lo_acc <- !is.na(nt["lower"]) && nt["lower"] < z^2
    hi_acc <- !is.na(nt["upper"]) && nt["upper"] < z^2
    runs <- rle(c(lo_acc, acc, hi_acc))
    ncomp <- sum(runs$values)
    type <- if (ncomp == 0) "empty" else if (ncomp >= 2) "disconnected" else {
      if (lo_acc && hi_acc) "whole line" else if (lo_acc) "open below" else if (hi_acc) "open above" else "bounded"
    }
    lower <- upper <- NA_real_
    if (type %in% c("bounded", "open below", "open above")) {
      g <- function(b) { s <- score_grid(d, b); s$U^2 - z^2 * s$V }
      k <- which(acc)
      lower <- if (lo_acc) -Inf else { i <- min(k); if (i == 1) -Inf else uniroot(g, bg[c(i - 1, i)], tol = 1e-9)$root }
      upper <- if (hi_acc) Inf else { i <- max(k); if (i == length(bg)) Inf else uniroot(g, bg[c(i, i + 1)], tol = 1e-9)$root }
    }
    list(type = type, ncomp = ncomp, lower = lower, upper = upper, neff = nt)
  })
}

score_set_fun <- function(d, zs) score_set(d, zs)

T_at <- function(d, b) { s <- score_grid(d, b); if (s$V > 0) s$U / sqrt(s$V) else NA_real_ }

method_names2 <- c("Robust Wald z", "Robust Wald n/(n-2) t", "MD t(n-2)", "KC t(n-2)", "Jackknife t(n-2)", "Robust score", "NB Wald", "NB likelihood ratio", "Bias-reduced NB Wald", "Quasi-Poisson t(n-2)", "Studentised permutation",
  "MD t(n-1)", "MD Satterthwaite t", "MD cap 0.9 t(n-2)", "Jackknife t(n-1)", "Jackknife Satterthwaite t", "Robust score Guo n/(n-1)", "NB Wald sandwich", "NB Wald oracle offset")

analyse2 <- function(d, beta, shape, nperm = 1000, alpha = 0.05, do_brnb = TRUE) {
  n <- d$n
  n1 <- sum(d$x == 1); n0 <- n - n1
  M <- length(method_names2)
  st <- rep(NA_real_, M); dfv <- rep(Inf, M); lo <- up <- rep(NA_real_, M)
  names(st) <- names(dfv) <- names(lo) <- names(up) <- method_names2
  fail <- character(0)
  diag <- c(cap = NA, neg = NA, hmin = NA, hmax = NA)
  bhat <- ag_fit(d)
  setci <- function(k, est, v, df) { st[k] <<- est / sqrt(v); dfv[k] <<- df; q <- if (is.finite(df)) qt(1 - alpha / 2, df) else qnorm(1 - alpha / 2); lo[k] <<- est - q * sqrt(v); up[k] <<- est + q * sqrt(v) }
  welch <- function(v1, v0) if (v1 <= 0 || v0 <= 0) n - 2 else (v1 + v0)^2 / (v1^2 / (n1 - 1) + v0^2 / (n0 - 1))
  if (is.finite(bhat)) {
    a <- ag_parts(bhat, d)
    h <- 1e-5
    dW <- (ag_parts(bhat + h, d)$W - ag_parts(bhat - h, d)$W) / (2 * h)
    Hraw <- -dW / a$I
    diag <- c(cap = sum(Hraw > 0.99), neg = sum(Hraw < 0), hmin = min(Hraw), hmax = max(Hraw))
    H <- pmin(Hraw, 0.99); H9 <- pmin(Hraw, 0.9)
    v <- sum(a$W^2) / a$I^2
    wm <- (a$W / (1 - H))^2 / a$I^2
    vmd <- sum(wm)
    vkc <- sum(a$W^2 / (1 - H)) / a$I^2
    setci(1, bhat, v, Inf); setci(2, bhat, v * n / (n - 2), n - 2); setci(3, bhat, vmd, n - 2); setci(4, bhat, vkc, n - 2)
    setci(12, bhat, vmd, n - 1); setci(13, bhat, vmd, welch(sum(wm[d$x == 1]), sum(wm[d$x == 0])))
    setci(14, bhat, sum((a$W / (1 - H9))^2) / a$I^2, n - 2)
    bj <- vapply(seq_len(n), function(i) ag_fit(drop_one(d, i), start = bhat), numeric(1))
    if (all(is.finite(bj))) {
      dj <- (n - 1) / n * (bj - mean(bj))^2
      setci(5, bhat, sum(dj), n - 2); setci(15, bhat, sum(dj), n - 1); setci(16, bhat, sum(dj), welch(sum(dj[d$x == 1]), sum(dj[d$x == 0])))
    } else fail <- c(fail, "jackknife leave-one-out undefined")
    for (k in c(6, 17)) lo[k] <- bhat
  } else fail <- c(fail, "LWYY estimate undefined")
  t0 <- T_at(d, 0)
  st[6] <- t0; st[17] <- t0 * sqrt(n / (n - 1))
  sl <- score_set_fun(d, zs = qnorm(1 - alpha / 2) * c(1, sqrt((n - 1) / n)))
  ss <- sl[[1]]; ssg <- sl[[2]]
  tb <- T_at(d, beta)
  dat <- data.frame(y = d$y, x = d$x, lt = log(d$cens), lo = shape * log(d$cens))
  Y1 <- sum(d$y[d$x == 1]); Y0 <- sum(d$y[d$x == 0])
  if (Y1 > 0 && Y0 > 0) {
    f1 <- nb_safe(MASS::glm.nb(y ~ x + offset(lt), data = dat))
    f0 <- nb_safe(MASS::glm.nb(y ~ 1 + offset(lt), data = dat))
    fo <- nb_safe(MASS::glm.nb(y ~ x + offset(lo), data = dat))
    if (!is.null(f1)) {
      cf <- summary(f1)$coefficients[2, 1:2]
      setci(7, cf[1], cf[2]^2, Inf)
      vs <- tryCatch(sandwich::sandwich(f1)[2, 2], error = function(e) NA)
      if (is.finite(vs)) setci(18, cf[1], vs, Inf)
      if (!is.null(f0)) st[8] <- sign(cf[1]) * sqrt(max(0, 2 * (as.numeric(logLik(f1)) - as.numeric(logLik(f0)))))
    } else fail <- c(fail, "NB fit failed")
    if (!is.null(fo)) { co <- summary(fo)$coefficients[2, 1:2]; setci(19, co[1], co[2]^2, Inf) }
    if (do_brnb) {
      fb <- nb_safe(brglm2::brnb(y ~ x + offset(lt), data = dat, type = "AS_mean"))
      cb <- if (!is.null(fb)) summary(fb)$coefficients[2, 1:2] else c(NA, NA)
      if (all(is.finite(cb))) setci(9, cb[1], cb[2]^2, Inf) else fail <- c(fail, "bias-reduced NB failed")
    }
    lr <- log((Y1 / sum(d$cens[d$x == 1])) / (Y0 / sum(d$cens[d$x == 0])))
    mu <- ifelse(d$x == 1, Y1 / sum(d$cens[d$x == 1]), Y0 / sum(d$cens[d$x == 0])) * d$cens
    phi <- sum((d$y - mu)^2 / mu) / (n - 2)
    setci(10, lr, phi * (1 / Y1 + 1 / Y0), n - 2)
  } else fail <- c(fail, "an arm has no events")
  P <- cbind(d$x, replicate(nperm, sample(d$x)))
  s <- pois_stat(d$y, d$cens, P)
  st[11] <- s[1]
  pperm <- c(up = mean(s >= s[1]), lo = mean(s <= s[1]))
  list(st = st, df = dfv, lo = lo, up = up, pperm = pperm, ss = ss, ssg = ssg, tb = tb, fail = fail, diag = diag, bhat = bhat)
}

code_rep <- function(r, beta, n, alpha = 0.05) {
  M <- length(method_names2)
  q <- ifelse(is.finite(r$df), qt(1 - alpha / 2, pmax(r$df, 1)), qnorm(1 - alpha / 2))
  st <- r$st
  avail <- !is.na(st)
  rlo <- avail & ((is.finite(st) & st < -q) | (is.infinite(st) & st < 0))
  rhi <- avail & ((is.finite(st) & st > q) | (is.infinite(st) & st > 0))
  rlo[11] <- r$pperm["lo"] <= alpha / 2
  rhi[11] <- r$pperm["up"] <= alpha / 2
  wald <- c(1:5, 7, 9, 10, 12:16, 18, 19)
  cidef <- rep(FALSE, M); cov <- rep(FALSE, M); wid <- rep(NA_real_, M)
  cidef[wald] <- !is.na(r$lo[wald]) & !is.na(r$up[wald]) & avail[wald]
  cov[wald] <- cidef[wald] & r$lo[wald] <= beta & r$up[wald] >= beta
  wid[wald] <- ifelse(cidef[wald], r$up[wald] - r$lo[wald], NA)
  zc <- qnorm(1 - alpha / 2)
  if (!is.na(r$tb)) {
    cidef[6] <- TRUE; cov[6] <- abs(r$tb) <= zc
    cidef[17] <- TRUE; cov[17] <- abs(r$tb) * sqrt(n / (n - 1)) <= zc
  }
  code <- as.integer(avail) + 2L * rlo + 4L * rhi + 8L * cidef + 16L * cov
  list(code = code, width = wid)
}

set_types <- c("bounded", "open below", "open above", "whole line", "disconnected", "empty")

rep_vector <- function(cr, r, d) {
  ss <- r$ss
  c(cr$code, cr$width, match(ss$type, set_types), ss$ncomp, ss$upper - ss$lower, ss$neff, match(r$ssg$type, set_types), r$diag,
    "LWYY estimate undefined" %in% r$fail, "jackknife leave-one-out undefined" %in% r$fail, "NB fit failed" %in% r$fail, "bias-reduced NB failed" %in% r$fail, "an arm has no events" %in% r$fail,
    r$bhat, sum(d$y), sum(d$y > 0), isTRUE(ss$near), isTRUE(ss$tail_conflict),
    isTRUE(ss$lower_tail_accepted), isTRUE(ss$upper_tail_accepted), isTRUE(ss$zero_var_point), !is.na(r$tb))
}

run_rep <- function(s, beta) {
  d <- sim_data2(s)
  r <- analyse2(d, beta, s$shape, do_brnb = s$brnb)
  rep_vector(code_rep(r, beta, d$n), r, d)
}
rep_cols <- c(paste0("code_", seq_along(method_names2)), paste0("width_", seq_along(method_names2)), "set_type", "set_ncomp", "set_width", "neff_lower", "neff_upper", "guo_set_type",
  "lev_cap", "lev_neg", "lev_min", "lev_max", "f_lwyy", "f_jack", "f_nb", "f_brnb", "f_noevents", "bhat", "events", "pts_with_events", "set_near", "set_tail_conflict", "set_lower_tail_accepted", "set_upper_tail_accepted", "set_zero_var_point", "score_available_at_truth")
