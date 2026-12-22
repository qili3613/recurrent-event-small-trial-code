suppressPackageStartupMessages({library(here); library(survival); library(parallel)})
source(here("R","summarise_v4.R"))
source(here("R","reference.R"))
source(here("R","audit_extra.R"))
source(here("R","audit_mask.R"))
source(here("R","stage_io.R"))
cg <- cgd[order(cgd$id, cgd$tstart), ]
pt <- cg[!duplicated(cg$id), c("id", "treat")]
pl <- pt$id[pt$treat == "placebo"]
make_cgd <- function(sel) {
  sub <- cg[cg$id %in% sel, ]; idx <- match(sub$id, sel); ev <- sub$status == 1
  list(x = sample(rep(0:1, length(sel) / 2)), cens = as.numeric(tapply(sub$tstop, idx, max) / 365.25), y = as.numeric(tabulate(idx[ev], length(sel))), id = idx[ev], t = sub$tstop[ev] / 365.25, n = length(sel))
}
rebuild_set <- function(rows) {
  r1 <- rows[1, ]
  comps <- if (is.na(r1$comp)) NULL else as.matrix(rows[, c("lower", "upper", "lower_closed", "upper_closed")])
  list(status = r1$status, type = r1$type, comps = comps, zero_var_point = r1$zero_var_point, lower_tail_accepted = r1$lower_tail_accepted, upper_tail_accepted = r1$upper_tail_accepted)
}
audit_record <- function(d,rows,truth,fast=FALSE) {
  ev <- ref_events(d)
  K <- length(unique(vapply(ev,function(e) length(e$et)/length(e$ct),numeric(1))))
  if(K>4) {
    b <- seq(-15,15,by=.002)
    tv <- if(fast) mask_grid(d,b)$T else ref_score(d,b)$T
    tl <- ref_score(d,c(-40,40))$T
  }
  do.call(rbind,lapply(c(6,17),function(m) {
    z <- qnorm(.975) * (if(m==17) sqrt(1-1/d$n) else 1)
    ss <- rebuild_set(rows[rows$method==m,,drop=FALSE])
    if(isTRUE(ss$zero_var_point))
      ss$bhat <- tryCatch(uniroot(function(x)ref_score(d,x)$U,c(-30,30),tol=1e-13)$root,
                          error=function(e) NA_real_)
    if(K<=4) {
      a <- gap_exact_check(d,ss,z)
      ok <- isTRUE(a$ok) && !isTRUE(a$needs_diagnosis)
      why <- if(is.null(a$reason)) "" else a$reason
    } else {
      prod <- grid_inside(ss,b)
      compare <- function(v) is.finite(v) & ((abs(v)<=z)==prod | abs(abs(v)-z)<1e-6)
      agree <- compare(tv)
      if(fast) {
        suspect <- !agree | abs(abs(tv)-z)<1e-6
        if(any(suspect)) {
          v <- tv
          v[suspect] <- ref_score(d,b[suspect])$T
          agree <- compare(v)
        }
      }
      ok <- isTRUE(all(agree) && all(is.finite(tl)) &&
            (isTRUE(ss$lower_tail_accepted)==(abs(tl[1])<=z)) &&
            (isTRUE(ss$upper_tail_accepted)==(abs(tl[2])<=z)))
      why <- if(ok) "" else "grid or tail"
    }
    if(!isTRUE(gap_probe_check(d,ss,z,truth))) {
      ok <- FALSE; why <- paste(why,"membership probe")
    }
    data.frame(method=m,K=K,reference=if(K<=4) "exact polynomial" else "mask grid 0.002",
               ok=ok,needs_diagnosis=!ok,type=ss$type,reason=why)
  }))
}
audit_cell <- function(st,k,plan,stage,g,cores,fast) {
  cm <- st$comps
  random <- plan$rep[plan$cell==k]
  flagged <- unique(cm$rep[cm$near %in% TRUE | cm$tail_conflict %in% TRUE |
                           cm$zero_var_point %in% TRUE | cm$status=="search failed"])
  enriched <- head(sort(unique(cm$rep[cm$type %in% c("disconnected","empty","empty with undefined point")])),50)
  roster <- data.frame(rep=c(random,flagged,enriched),
                       sample=rep(c("random","flagged","enriched"),lengths(list(random,flagged,enriched))))
  if(!nrow(roster)) return(NULL)
  ids <- unique(roster$rep)
  stopifnot(!anyDuplicated(st$reps$rep), all(ids %in% st$reps$rep))
  seeds <- st$reps$seed[match(ids,st$reps$rep)]
  small <- cm[cm$rep %in% ids,,drop=FALSE]
  sets <- split(small,small$rep)
  s <- as.list(g[k,])
  check_one <- function(i) {
    ds <- as.integer(strsplit(seeds[i]," ",fixed=TRUE)[[1]])
    RNGkind("L'Ecuyer-CMRG"); assign(".Random.seed",ds,envir=globalenv())
    d <- if(s$type=="cgd") make_cgd(sample(pl,s$n)) else sim_data2(s)
    a <- audit_record(d,sets[[as.character(ids[i])]],s$truth,fast)
    data.frame(rep=ids[i],a)
  }
  a <- mclapply(seq_along(ids),check_one,mc.cores=cores)
  stopifnot(all(vapply(a,function(z) is.data.frame(z) && nrow(z)==2,logical(1))))
  out <- merge(roster,do.call(rbind,a),by="rep")
  stopifnot(nrow(out)==2*nrow(roster),!anyDuplicated(out[c("sample","rep","method")]))
  data.frame(stage=stage,cell=k,out)
}
audit_stream <- function(root,stage,cores=4L,fast=FALSE) {
  g <- build_grid()
  stopifnot(stage %in% c("main","extension"),cores>=1)
  code <- stage_fingerprint(root)
  cells <- stage_cells(root,stage)
  if(stage=="main") {
    stopifnot(setequal(cells,g$cell))
    fn <- here("output","v4","audit_indices_frozen.csv")
    stopifnot(unname(tools::md5sum(fn))=="6a9626d2a57517ad7238d81e46964aa9")
    plan <- read.csv(fn)
    stopifnot(setequal(plan$cell,g$cell[g$changing_risk]),nrow(plan)==4600L)
  } else {
    decision <- readRDS(file.path(root,"decision_stream.rds"))
    stopifnot(identical(decision$code,code),length(cells)>0,setequal(cells,decision$cells),
              all(cells %in% 1:8))
    fn <- here("output","v4","extension_candidates.csv")
    stopifnot(unname(tools::md5sum(fn))=="d50bb2f3b7ab9b3ef8f7594afad36fba")
    plan <- read.csv(fn)
    plan <- plan[plan$cell %in% cells,]
    stopifnot(setequal(cells,plan$cell))
  }
  stopifnot(!anyDuplicated(plan),all(table(plan$cell)==25L))
  result <- do.call(rbind,lapply(cells,function(k) {
    st <- cell_data(root,stage,k,code,g)
    audit_cell(st,k,plan,stage,g,cores,fast)
  }))
  stopifnot(sum(result$sample=="random")==2*nrow(plan))
  write.csv(result,file.path(root,paste0("audit_",stage,".csv")),row.names=FALSE)
  print(table(result$sample,result$ok))
  if(!all(result$ok)) stop("Audit discrepancies require diagnosis before reporting")
  invisible(result)
}
if(sys.nframe()==0) audit_stream(Sys.getenv("OUT_DIR",here("output","v4")),
    Sys.getenv("STAGE","main"),as.integer(Sys.getenv("CORES","4")),Sys.getenv("MASK_FAST","0")=="1")
