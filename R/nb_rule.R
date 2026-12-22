nb_rule_version <- "strict 3"
nb_fit <- function(formula, data, type = c("glm.nb", "brnb")) {
  type <- match.arg(type)
  warns <- character(0)
  f <- withCallingHandlers(tryCatch({
    fit <- if (type == "glm.nb") MASS::glm.nb(formula, data = data) else brnb_guarded(formula, data)
    cf <- summary(fit)$coefficients
    list(fit = fit, cf = cf)
  }, error = function(e) list(error = conditionMessage(e))), warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (!is.null(f$error)) {
    why <- if (startsWith(f$error, "guard:")) f$error else "error"
    return(list(status = why, warns = length(warns), ll = NA_real_))
  }
  fit <- f$fit; cf <- f$cf
  ll <- tryCatch(as.numeric(logLik(fit)), error = function(e) NA_real_)
  status <- if (!is.null(fit$rank) && fit$rank != length(coef(fit))) "rank deficient"
    else if (!is.null(fit$converged) && !isTRUE(fit$converged)) "not converged"
    else if (!is.matrix(cf) || nrow(cf) != length(coef(fit)) || ncol(cf) < 2 || !all(is.finite(coef(fit))) || !all(is.finite(cf[, 1:2]))) "nonfinite coefficient or SE"
    else if (length(ll) != 1 || !is.finite(ll)) "nonfinite likelihood"
    else "ok"
  list(status = status, fit = fit, cf = cf, ll = ll, warns = length(warns), th_warn = !is.null(fit$th.warn))
}

brnb_guarded <- function(formula, data, total = 100L, max_disp = 10, max_coef = 6, step = 2L) {
  pf <- suppressWarnings(glm(formula, family = poisson, data = data))
  th <- tryCatch(suppressWarnings(MASS::theta.ml(pf$y, fitted(pf), limit = 25)), error = function(e) NA_real_)
  if (is.finite(th) && 1 / th > max_disp) stop("guard: dispersion at start")
  f <- brglm2::brnb(formula, data = data, type = "AS_mean", maxit = step)
  it <- step
  repeat {
    if (isTRUE(f$converged)) return(f)
    if (!all(is.finite(coef(f))) || length(f$dispersion) != 1L || !is.finite(f$dispersion))
      stop("guard: nonfinite iterate")
    if (f$dispersion > max_disp) stop("guard: dispersion")
    if (any(abs(coef(f)) > max_coef)) stop("guard: coefficient")
    if (it >= total) return(f)
    n_more <- min(step, total - it)
    f <- brglm2::brnb(formula, data = data, type = "AS_mean", maxit = n_more, start = c(coef(f), f$dispersion))
    it <- it + n_more
  }
}
