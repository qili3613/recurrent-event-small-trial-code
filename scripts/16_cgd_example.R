suppressPackageStartupMessages({library(here); library(survival)})
Sys.setenv(GAP_FAST="1")
source(here("R","core.R")); source(here("R","grid.R"))
cg <- cgd[order(cgd$id, cgd$tstart), ]
ids <- unique(cg$id); pt <- cg[!duplicated(cg$id), c("id","treat")]
make_d <- function(sel) {
  sub <- cg[cg$id %in% sel, ]; idx <- match(sub$id, sel); ev <- sub$status == 1
  list(x = as.numeric(tapply(sub$treat == "rIFN-g", idx, any)), cens = as.numeric(tapply(sub$tstop, idx, max) / 365.25),
       y = as.numeric(tabulate(idx[ev], length(sel))), id = idx[ev], t = sub$tstop[ev] / 365.25, n = length(sel))
}
s <- list(truth = 1, target_nb = 1, target_crude = 1, shape = 1, brnb = TRUE)
tab <- function(d, label) {
  RNGkind("L'Ecuyer-CMRG"); set.seed(20261223)
  r <- analyse4(d, s, nperm = 9999)
  n <- d$n; out <- list()
  for (k in 1:19) {
    if (k %in% c(6, 17)) {
      zc <- qnorm(.975) * (if (k == 6) 1 else sqrt((n - 1) / n))
      ss <- r$sets[[if (k == 6) 1 else 2]]
      cp <- ss$comps
      txt <- if (is.null(cp) || !nrow(cp)) ss$type else paste(sprintf("%s%.4g, %.4g%s", ifelse(cp[, 3] == 1, "[", "("), exp(cp[, 1]), exp(cp[, 2]), ifelse(cp[, 4] == 1, "]", ")")), collapse = " U ")
      p <- if (r$status[k] == "ok") 2 * pnorm(-abs(r$stat[k] / (if (k == 6) 1 else sqrt(n / (n - 1))))) * 1 else NA
      if (k == 17 && r$status[k] == "ok") p <- 2 * pnorm(-abs(r$stat[k]))
      out[[k]] <- data.frame(data = label, method = k, label = method_names4[k], rr = exp(r$bhat), lower = NA, upper = NA, set = txt, type = ss$type, p = p)
    } else if (k == 11) {
      out[[k]] <- data.frame(data = label, method = k, label = method_names4[k], rr = NA, lower = NA, upper = NA, set = "", type = "", p = min(1, 2 * min(r$pperm)))
    } else if (k == 8) {
      out[[k]] <- data.frame(data = label, method = k, label = method_names4[k], rr = exp(r$est[7]), lower = NA, upper = NA, set = "", type = r$status[k], p = if (r$status[k] == "ok") 2 * pnorm(-abs(r$stat[k])) else NA)
    } else {
      q <- if (is.finite(r$df[k])) qt(.975, r$df[k]) else qnorm(.975)
      ok <- r$status[k] == "ok"
      out[[k]] <- data.frame(data = label, method = k, label = method_names4[k], rr = if (ok) exp(r$est[k]) else NA,
        lower = if (ok) exp(r$est[k] - q * r$se[k]) else NA, upper = if (ok) exp(r$est[k] + q * r$se[k]) else NA, set = "", type = r$status[k],
        p = if (ok) (if (is.finite(r$df[k])) 2 * pt(-abs(r$stat[k]), r$df[k]) else 2 * pnorm(-abs(r$stat[k]))) else NA)
    }
  }
  do.call(rbind, out)
}
d <- make_d(ids)
set.seed(20261222)
sel <- c(sample(pt$id[pt$treat == "placebo"], 15), sample(pt$id[pt$treat == "rIFN-g"], 15))
ds <- make_d(sel)
res <- rbind(tab(d, "full trial"), tab(ds, "subsample of 30"))
desc <- data.frame(data = rep(c("full trial", "subsample of 30"), each = 2), arm = rep(c("placebo", "interferon gamma"), 2),
  patients = c(sum(d$x == 0), sum(d$x == 1), sum(ds$x == 0), sum(ds$x == 1)),
  events = c(sum(d$y[d$x == 0]), sum(d$y[d$x == 1]), sum(ds$y[ds$x == 0]), sum(ds$y[ds$x == 1])),
  years = c(sum(d$cens[d$x == 0]), sum(d$cens[d$x == 1]), sum(ds$cens[ds$x == 0]), sum(ds$cens[ds$x == 1])))
dir.create(here("output", "production_v7", "tables"), showWarnings = FALSE)
write.csv(res, here("output", "production_v7", "tables", "cgd_example.csv"), row.names = FALSE)
write.csv(desc, here("output", "production_v7", "tables", "cgd_description.csv"), row.names = FALSE)
fit <- coxph(Surv(tstart, tstop, status) ~ I(treat == "rIFN-g") + cluster(id), data = cg, ties = "breslow")
cat("coxph", coef(fit), sqrt(fit$var[1, 1]), " own", res$rr[1], log(res$rr[1]) / res$p[1] * 0, "\n")
print(desc); print(res[, c("data", "method", "rr", "lower", "upper", "set", "p")], digits = 3)
