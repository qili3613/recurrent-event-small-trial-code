suppressPackageStartupMessages(library(here))
source(here("R","decide.R"))
r <- readRDS(here("output","production_v7","decision_stream.rds"))
x <- r$reasons
lab <- c("Robust Wald z","Robust Wald n/(n-2) t","MD t","KC t","Jackknife t","Robust score","NB Wald","NB likelihood ratio","Bias-reduced NB","Quasi-Poisson t","Permutation")
nt <- function(p, c) near_threshold(p, c, 10000)
x$why <- vapply(seq_len(nrow(x)), function(i) {
  z <- x[i, ]; w <- c()
  if (nt(z$rej_two, .06)) w <- c(w, sprintf("two-sided %.2f%%", 100 * z$rej_two))
  if (nt(z$rej_lo, .0325)) w <- c(w, sprintf("lower %.2f%%", 100 * z$rej_lo))
  if (nt(z$rej_hi, .0325)) w <- c(w, sprintf("upper %.2f%%", 100 * z$rej_hi))
  if (nt(z$avail_null, .95)) w <- c(w, sprintf("availability %.2f%%", 100 * z$avail_null))
  if (z$method %in% rule$interval_methods && !is.na(z$single_bounded) && nt(z$single_bounded, .90)) w <- c(w, sprintf("single bounded %.2f%%", 100 * z$single_bounded))
  paste(w, collapse = ", ")
}, character(1))
x$label <- lab[x$method]
write.csv(x, here("output","traceability","extension_reasons_by_cell.csv"), row.names = FALSE)
for (k in sort(unique(x$cell))) {
  y <- x[x$cell == k, ]
  cat("| ", k, " | ", paste0(y$label, " (", y$why, ")", collapse = ". "), " | ", if (any(y$method != 9)) "Yes" else "No", " |\n", sep = "")
}
