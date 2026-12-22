suppressPackageStartupMessages(library(here))
source(here("R", "grid.R"))
g <- build_grid()
cells <- g$cell[g$changing_risk]
plan <- do.call(rbind, lapply(cells, function(k) { set.seed(20277000 + k); data.frame(cell = k, rep = sort(sample.int(g$reps[k], 25))) }))
dir.create(here("output", "v4"), recursive = TRUE, showWarnings = FALSE)
write.csv(plan, here("output", "v4", "audit_indices_frozen.csv"), row.names = FALSE)
cat(nrow(plan), "random audit replicates frozen over", length(cells), "cells\n")
