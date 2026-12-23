suppressPackageStartupMessages(library(here))
source(here("R","core.R"))
z <- qnorm(0.975)
x <- c(rep(1, 10), rep(0, 10))
cens <- c(rep(1, 10), 1, rep(0.1, 9))
id <- c(12:20, rep(11, 8), 1:7)
t <- c(seq(0.01, 0.09, length.out = 9), seq(0.2, 0.9, length.out = 15))
y <- tabulate(id, 20)
d <- list(x = x, cens = cens, y = y, id = id, t = t, n = 20)
s <- score_set4(d, z)[[1]]
cat("type", s$type, "branch", s$branch, "pieces", s$ncomp, "\n")
print(exp(s$comps[, c("lower", "upper")]))
cat("bhat ratio", exp(s$bhat), "\n")
for (r in c(0.01, 0.05, 0.2, 1, 10)) cat("ratio", r, "T", T_at(d, log(r)), "\n")
cat("tails", s$tails, "\n")
ends <- exp(s$comps[,c("lower","upper"),drop=FALSE])
stopifnot(s$type=="disconnected", nrow(ends)==2L,
  max(abs(as.numeric(as.matrix(ends))-c(0.032481931,0.337188215,0.108523255,4.378862349)))<1e-6,
  abs(T_at(d,log(0.2)))>z, abs(T_at(d,0))<z)
