.gaplib <- normalizePath(here::here("native",paste0("gapfast",.Platform$dynlib.ext)),mustWork=TRUE)
.gapdll <- if ("gapfast" %in% names(getLoadedDLLs())) getLoadedDLLs()[["gapfast"]] else dyn.load(.gaplib)
stopifnot(identical(normalizePath(.gapdll[["path"]]),.gaplib))
.gapsym <- getNativeSymbolInfo("gap4_native",PACKAGE=.gapdll)
.gapcall <- function(d,b,mode=0L) {
  n <- length(d$x); ne <- length(d$t); nb <- length(b)
  stopifnot(n==d$n,length(d$cens)==n,length(d$id)==ne,nb>0L)
  v <- .C(.gapsym,as.integer(n),as.integer(ne),as.integer(d$x),as.double(d$cens),
          as.integer(d$id),as.double(d$t),as.integer(nb),as.double(b),as.integer(mode),
          u=double(if (mode==2L) n else nb), v=double(nb), status=integer(1))
  if (v$status!=0L) stop("gap4_native input or runtime error ",v$status)
  if (mode==2L) {
    v$u[v$u>1e50] <- NA_real_
    return(v$u)
  }
  list(U=v$u,V=v$v)
}
gap_deletions <- function(d,b) .gapcall(d,b,2L)
score_grid <- function(d,bgrid) {
  if (!length(bgrid)) return(list(U=numeric(),V=numeric()))
  if (!length(d$t)) return(list(U=numeric(length(bgrid)),V=numeric(length(bgrid))))
  .gapcall(d,bgrid)
}

gap_search_grid <- function(d,b) {
  if (any(abs(b)>300)) .gapcall(d,b,1L) else score_grid(d,b)
}
G_fun <- function(d,b,z) {
  s <- gap_search_grid(d,b)
  s$U^2-z^2*s$V
}
gap_grid_once <- function(d,b) {
  cache <- d[[".gap4"]]
  if (is.environment(cache) && identical(cache$grid,b)) return(cache$value)
  s <- score_grid(d,b)
  if (is.environment(cache)) {cache$grid <- b; cache$value <- s}
  s
}
.gap4_original_search <- score_set4
score_set4 <- function(d,zs) {
  d[[".gap4"]] <- new.env(parent=emptyenv())
  .gap4_original_search(d,zs)
}

score_roots <- function(d, z, step = 0.02, lim = 15, ext = 60, ext_step = 0.5, margin = 4, extra = numeric(0)) {
  bg <- sort(unique(c(seq(-ext, -lim, by = ext_step), seq(-lim, lim, by = step), seq(lim, ext, by = ext_step), extra[is.finite(extra) & abs(extra) < ext])))
  sg <- gap_grid_once(d, bg)
  t2 <- ifelse(sg$V > 0, sg$U^2 / sg$V, NA_real_)
  g <- sg$U^2 - z^2 * sg$V
  nb <- length(bg)
  ext_pts <- numeric(0)
  near_pts <- numeric(0)
  near <- FALSE
  okv <- is.finite(t2)
  dd <- diff(t2)
  left <- head(dd,-1L); right <- tail(dd,-1L)
  idx <- which(is.finite(left) & is.finite(right) &
    (sign(left)!=sign(right) | left==0 | right==0)) + 1L
  if (length(idx)) {
    a <- t2[idx-1L]; b <- t2[idx]; c3 <- t2[idx+1L]
    max_side <- dd[idx-1L]>=0 & dd[idx]<=0
    slack <- margin*abs(a-2*b+c3)+1e-9
    dist <- ifelse(max_side,z^2-pmax(a,b,c3),pmin(a,b,c3)-z^2)
    idx <- idx[which(dist>0 & dist<=slack)]
  }
  for (k in idx) {
    if (!all(okv[(k - 1):(k + 1)])) next
    if (sign(dd[k - 1]) != sign(dd[k]) || dd[k - 1] == 0 || dd[k] == 0) {
      lo <- bg[k - 1]; hi <- bg[k + 1]
      ismax <- dd[k - 1] >= 0 && dd[k] <= 0
      win <- t2[(k - 1):(k + 1)]
      mg <- margin * abs(win[1] - 2 * win[2] + win[3]) + 1e-9
      if (ismax && (max(win) >= z^2 || z^2 - max(win) > mg)) next
      if (!ismax && (min(win) <= z^2 || min(win) - z^2 > mg)) next
      o <- optimize(function(b) T2_fun(d, b), c(lo, hi), maximum = ismax, tol = 1e-12)
      bstar <- if (ismax) o$maximum else o$minimum
      ext_pts <- c(ext_pts, bstar)
      vstar <- if (ismax) o$objective else o$objective
      if (is.finite(vstar) && abs(sqrt(vstar) - z) < 1e-7) { near <- TRUE; near_pts <- c(near_pts, bstar) }
    }
  }
  pts <- sort(unique(c(bg, ext_pts)))
  at <- match(pts,bg)
  gp <- g[at]
  new <- which(is.na(at))
  if (length(new)) gp[new] <- G_fun(d,pts[new],z)
  roots <- numeric(0)
  lval <- head(gp,-1L); rval <- tail(gp,-1L)
  crossing <- which(is.finite(lval) & is.finite(rval) &
    (lval==0 | (rval!=0 & sign(lval)!=sign(rval))))
  for (k in crossing) {
    if (!is.finite(gp[k]) || !is.finite(gp[k + 1])) next
    if (gp[k] == 0) roots <- c(roots, pts[k])
    else if (sign(gp[k]) != sign(gp[k + 1]) && gp[k + 1] != 0) roots <- c(roots, uniroot(function(b) G_fun(d, b, z), pts[c(k, k + 1)], tol = 1e-12)$root)
  }
  if (length(pts) && is.finite(gp[length(pts)]) && gp[length(pts)] == 0) roots <- c(roots, pts[length(pts)])
  list(roots = sort(unique(roots)), near = near, near_pts = near_pts, bmin = min(pts), bmax = max(pts))
}

