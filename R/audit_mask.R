mask_basis <- function(d) {
  ev <- ref_events(d)
  A <- vapply(ev,function(e) length(e$et),integer(1))
  C <- vapply(ev,function(e) length(e$ct),integer(1))
  keys <- paste(A,C,sep="/")
  ix <- match(keys,unique(keys))
  L <- length(unique(keys))
  stopifnot(L>0)
  H <- matrix(0,d$n+1L,3L*L)
  for (j in seq_along(ev)) {
    e <- ev[[j]]; i <- e$owner; k <- ix[j]
    own <- if (d$x[i]==1) k else k+L
    H[c(i,d$n+1L),own] <- H[c(i,d$n+1L),own]+1
    col <- 2L*L+k
    H[e$et,col] <- H[e$et,col]-1/A[j]
    H[e$ct,col] <- H[e$ct,col]+1/C[j]
  }
  list(H=H,log_odds=(log(A)-log(C))[!duplicated(keys)])
}
mask_grid <- function(d,b,block=1024L) {
  a <- mask_basis(d)
  u <- v <- numeric(length(b))
  for(first in seq.int(1L,length(b),by=block)) {
    j <- first:min(length(b),first+block-1L)
    l <- outer(a$log_odds,b[j],"+")
    p <- plogis(l); q <- plogis(-l)
    mat <- a$H %*% rbind(q,-p,p*q)
    u[j] <- mat[d$n+1L,]
    v[j] <- colSums(mat[seq_len(d$n),,drop=FALSE]^2)
  }
  list(U=u,V=v,T=ifelse(v>0,u/sqrt(v),NA_real_))
}
grid_inside <- function(ss,b) {
  out <- rep(FALSE,length(b))
  if(ss$status!="constructed" || is.null(ss$comps)) return(out)
  for(j in seq_len(nrow(ss$comps))) {
    a <- ss$comps[j,]
    out <- out | ((b>a[1] | (b==a[1] & a[3]==1)) & (b<a[2] | (b==a[2] & a[4]==1)))
  }
  out
}
