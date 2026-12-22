suppressPackageStartupMessages(library(here))
source(here("R", "decision_rule.R"))

near_threshold <- function(p, c0, R) {
  a <- round(400*c0)
  stopifnot(abs(a/400-c0)<1e-14,all(R==10000),
            all(is.na(p) | abs(p*R-round(p*R))<1e-7))
  (400*round(p*R)-R*a)^2 <= rule$borderline_k^2*R*a*(400-a)
}
pass_size <- function(r) r$rej_two <= rule$two_sided_max & r$rej_lo <= rule$one_sided_max & r$rej_hi <= rule$one_sided_max
extension_cells <- function(tab) {
  keys <- c(rule$small_trial_cells, rule$primary_cells)
  a <- tab[tab$cell %in% keys & tab$method %in% rule$primary_test_methods, , drop = FALSE]
  stopifnot(nrow(a) == length(keys) * length(rule$primary_test_methods), !anyDuplicated(a[c("cell", "method")]), all(a$reps == 10000))
  hit <- near_threshold(a$rej_two, rule$two_sided_max, a$reps) | near_threshold(a$rej_lo, rule$one_sided_max, a$reps) |
    near_threshold(a$rej_hi, rule$one_sided_max, a$reps) | near_threshold(a$avail_null, rule$availability_min, a$reps) |
    (a$method %in% rule$interval_methods & near_threshold(a$single_bounded, rule$interval_success_min, a$reps))
  stopifnot(!anyNA(hit))
  list(cells = sort(unique(a$cell[hit])), reasons = a[hit, c("cell", "method", "rej_two", "rej_lo", "rej_hi", "avail_null", "single_bounded")])
}
decide_pooled <- function(tab, grid) {
  out <- list()
  for (meth in rule$primary_test_methods) {
    pr <- tab[tab$method == meth & tab$cell %in% rule$primary_cells, ]
    st <- tab[tab$method == meth & tab$cell %in% rule$small_trial_cells, ]
    br <- tab[tab$method == meth & tab$cell %in% broader_cells(grid), ]
    out[[length(out) + 1]] <- data.frame(method = meth,
      primary_cells_present = nrow(pr), primary_size_pass = nrow(pr) == length(rule$primary_cells) && all(pass_size(pr)),
      primary_availability_pass = nrow(pr) == length(rule$primary_cells) && all(pr$avail_null >= rule$availability_min),
      small_trial_pass = nrow(st) == length(rule$small_trial_cells) && all(pass_size(st)) && all(st$avail_null >= rule$availability_min),
      broader_cells_present = nrow(br), broader_unconditional_size_pass = nrow(br) == length(broader_cells(grid)) && all(pass_size(br)),
      conservative_primary_cells = sum(pr$rej_two < rule$conservative_below))
  }
  tests <- do.call(rbind, out)
  rec_tests <- tests$method[tests$primary_size_pass & tests$primary_availability_pass]
  ic <- interval_cells(grid)
  ints <- do.call(rbind, lapply(rule$interval_methods, function(meth) {
    r <- tab[tab$method == meth & tab$cell %in% ic, ]
    data.frame(method = meth, cells_present = nrow(r), min_single_bounded = if (nrow(r)) min(r$single_bounded) else NA,
      success_pass = nrow(r) == length(ic) && all(r$single_bounded >= rule$interval_success_min),
      coverage_pass = nrow(r) == length(ic) && !anyNA(r$cover_given_avail) && all(r$cover_given_avail >= rule$coverage_range[1] & r$cover_given_avail <= rule$coverage_range[2]))
  }))
  list(tests = tests, intervals = ints, recommended_tests = rec_tests,
    recommended_intervals = ints$method[ints$success_pass & ints$coverage_pass & ints$method %in% rec_tests])
}
check_stage_keys <- function(m, grid, cells, n_per_cell) {
  stopifnot(!anyNA(m[c("cell", "rep", "method")]), setequal(unique(m$cell), cells))
  for (k in cells) {
    ix <- which(m$cell == k)
    n <- if (length(n_per_cell) == 1) n_per_cell else n_per_cell[k]
    stopifnot(length(ix) == 19 * n, all(m$method[ix] %in% 1:19), all(m$rep[ix] %in% seq_len(n)), !anyDuplicated(m[ix, c("rep", "method")]))
  }
}
decide <- function(main, extension = NULL, grid = build_grid(), summarise = summarise_methods) {
  check_stage_keys(main, grid, grid$cell, grid$reps)
  main$stage <- "main"
  stage1 <- summarise(main)
  ext <- extension_cells(stage1)
  if (length(ext$cells) && is.null(extension)) return(list(state = "pending extension", cells = ext$cells, reasons = ext$reasons, stage1 = stage1))
  if (!length(ext$cells) && !is.null(extension) && nrow(extension)) stop("Extension data supplied but no cell was triggered")
  pooled <- stage1; stage2 <- NULL
  if (length(ext$cells)) {
    have <- vapply(ext$cells, function(k) sum(extension$cell == k), numeric(1))
    if (any(have < 19 * rule$extension_reps)) return(list(state = "pending extension", cells = ext$cells, reasons = ext$reasons, stage1 = stage1, incomplete = ext$cells[have < 19 * rule$extension_reps]))
    check_stage_keys(extension, grid, ext$cells, rule$extension_reps)
    extension$stage <- "extension"
    stage2 <- summarise(extension)
    ex <- extension; ex$rep <- ex$rep + 10000L
    both <- rbind(main[main$cell %in% ext$cells, , drop = FALSE], ex)
    stopifnot(!anyDuplicated(both[c("cell", "rep", "method")]))
    tt <- summarise(both)
    stopifnot(all(tt$reps == 10000 + rule$extension_reps))
    pooled <- rbind(stage1[!stage1$cell %in% ext$cells, , drop = FALSE], tt)
    pooled <- pooled[order(pooled$cell, pooled$method), ]
  }
  list(state = "final", cells = ext$cells, reasons = ext$reasons, stage1 = stage1, stage2 = stage2, pooled = pooled, decision = decide_pooled(pooled, grid))
}
