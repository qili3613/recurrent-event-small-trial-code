library(here)
library(survival)
source(here("R", "functions.R"))
set.seed(20261222)
d <- sim_data(40, mu = 4, nu1 = 1.5, nu0 = 1.5, rr = 0.6)
long <- do.call(rbind, lapply(seq_len(d$n), function(i) {
  ti <- sort(d$t[d$id == i])
  st <- c(0, ti)
  en <- c(ti, d$cens[i])
  data.frame(id = i, x = d$x[i], start = st, stop = en, status = c(rep(1, length(ti)), 0))
}))
long <- long[long$stop > long$start, ]
fit <- coxph(Surv(start, stop, status) ~ x + cluster(id), data = long, ties = "breslow")
own_b <- ag_fit(d)
own <- ag_parts(own_b, d)
own_se <- sqrt(sum(own$W^2) / own$I^2)
a0 <- ag_parts(0, d)
own_rs <- a0$U^2 / sum(a0$W^2)
dfb <- residuals(fit, type = "dfbeta", collapse = long$id)
fit0 <- coxph(Surv(start, stop, status) ~ x + cluster(id), data = long, ties = "breslow", init = 0, control = coxph.control(iter.max = 0))
sc <- residuals(fit0, type = "score", collapse = long$id)
out <- data.frame(
  quantity = c("log rate ratio", "robust SE", "robust score statistic", "max abs diff dfbeta", "max abs diff score residual at 0"),
  coxph = c(coef(fit), sqrt(fit$var[1, 1]), fit$rscore, NA, NA),
  own = c(own_b, own_se, own_rs, max(abs(dfb - own$W / own$I)), max(abs(sc - a0$W))))
print(out, digits = 10)
write.csv(out, here("output", "validation_vs_coxph.csv"), row.names = FALSE)
r <- analyse(d)
print(r)
