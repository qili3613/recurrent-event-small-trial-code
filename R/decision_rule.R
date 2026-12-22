rule <- list(
  frozen = "2026-12-22, version 4, before any main-grid result",
  primary_test_methods = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11),
  sensitivity_methods = c(12, 13, 14, 15, 16, 17, 18, 19),
  interval_methods = c(1, 2, 3, 4, 5, 6, 7, 9, 10),
  primary_cells = 3:8,
  small_trial_cells = 1:2,
  two_sided_max = 0.060,
  one_sided_max = 0.0325,
  conservative_below = 0.035,
  availability_min = 0.95,
  interval_success_min = 0.90,
  coverage_range = c(0.930, 0.975),
  extension_reps = 15000,
  borderline_k = 2
)
broader_cells <- function(grid) {
  within <- c("decision", "core", "alloc 2:1", "alloc 3:1", "unequal heterogeneity, experimental 0.5", "unequal heterogeneity, experimental 1.5",
    "2:1 and unequal heterogeneity, experimental 0.5", "2:1 and unequal heterogeneity, experimental 1.5", "lognormal frailty", "two-point frailty",
    "decreasing baseline", "constant baseline", "constant baseline, no dropout", "increasing baseline, no dropout", "sparse events m 0.5", "dense events m 30",
    "dropout 50%", "early-heavy dropout", "staggered entry", "event dependence", "refractory period", "terminal event", "CGD resampling",
    "unequal dropout, constant baseline", "sparse events m 0.5, alloc 3:1")
  grid$cell[grid$block %in% within & grid$rr == 1 & grid$n >= 20]
}
stress_cells <- function(grid) grid$cell[grid$block %in% c("unequal dropout", "crude-null diagnostic, unequal dropout")]
interval_cells <- function(grid) {
  p <- grid$cell[grid$block == "power" & grid$rr == 0.5 & grid$nu1 == 1.5 & grid$n %in% c(20, 30, 40)]
  c(rule$primary_cells, p)
}
