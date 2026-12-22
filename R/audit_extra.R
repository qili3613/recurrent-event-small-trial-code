gap_sturm <- function(p) {
  p <- pq_trim(p)
  if(length(p)==1L) return(list(p))
  s <- list(p,pq_trim(pq_deriv(p)))
  repeat {
    r <- pq_rem(s[[length(s)-1L]],s[[length(s)]])
    if(length(r)==1L && r[1]==0) break
    s[[length(s)+1L]] <- -r
    if(length(r)==1L) break
  }
  s
}
gap_variations <- function(seq,x) {
  f <- function(p) {
    if(identical(x,"zero")) {
      signs <- as.numeric(sign(p))
      nz <- which(signs!=0)
      if(!length(nz)) return(0)
      return(signs[nz[1]])
    }
    if(identical(x,"infinity")) return(as.numeric(sign(p[length(p)])))
    pq_eval_sign(p,x)
  }
  ss <- vapply(seq,f,numeric(1))
  sum(diff(ss[ss!=0])!=0)
}
gap_nroots <- function(seq,lo="zero",hi="infinity") {
  gap_variations(seq,lo)-gap_variations(seq,hi)
}
gap_exact_check <- function(d,ss,z,tol=1e-7) {
  bad <- function(reason) list(ok=FALSE,needs_diagnosis=TRUE,reason=reason)
  rp <- ref_poly(d,z^2)
  if(is.null(rp)) return(list(ok=identical(ss$status,"unavailable"),needs_diagnosis=FALSE))
  if(ss$status!="constructed") return(bad("no constructed set"))
  cm <- ss$comps
  if(is.null(cm)) cm <- matrix(numeric(0),0,4,dimnames=list(NULL,c("lower","upper","lower_closed","upper_closed")))
  if(nrow(cm) && (anyNA(cm)||any(cm[,1]>cm[,2]))) return(bad("malformed components"))
  if(nrow(cm)>1 && any(head(cm[,2],-1)>tail(cm[,1],-1))) return(bad("overlapping components"))
  jj <- rp$J; ll <- rp$L
  jzero <- length(jj)==1L && jj[1]==0
  s <- gap_sturm(if(jzero) ll else jj)
  l <- gap_sturm(ll)
  if(gap_nroots(l)!=as.integer(isTRUE(ss$zero_var_point))) return(bad("variance zero mismatch"))
  point <- if(isTRUE(ss$zero_var_point)) ss$bhat else numeric(0)
  if(isTRUE(ss$zero_var_point) && (length(point)!=1L || !is.finite(point))) return(bad("missing variance zero"))
  vertices <- sort(unique(c(as.numeric(cm[,1:2]),point)))
  v <- vertices[is.finite(vertices)]
  if(gap_nroots(s)!=length(v)) return(bad("extra/missing polynomial roots, inspect tangencies"))
  if(length(v)>1 && any(diff(v)<2*tol)) return(bad("close roots"))

  for(b in v) {
    if(abs(b)>650) return(bad("outside numeric bracket range"))
    a <- as.bigq(exp(b-tol)); h <- as.bigq(exp(b+tol))
    if(gap_nroots(s,a,h)!=1) return(bad("endpoint not near a root"))
    hole <- gap_nroots(l,a,h)==1
    closed <- c(cm[cm[,1]==b,3],cm[cm[,2]==b,4])
    if(length(closed) && any(closed!=as.numeric(!hole))) return(bad("endpoint inclusion"))
    if(in_set(ss,b)!=(!hole)) return(bad("root membership"))
  }
  signs <- as.numeric(sign(jj))
  left <- jzero || signs[which(signs!=0)[1]]>0
  right <- jzero || tail(signs,1)>0
  if(isTRUE(ss$lower_tail_accepted)!=left || isTRUE(ss$upper_tail_accepted)!=right) return(bad("tail sign"))
  if((nrow(cm)>0 && cm[1,1]==-Inf)!=left || (nrow(cm)>0 && cm[nrow(cm),2]==Inf)!=right) return(bad("component tails"))
  probes <- if(!length(v)) 0 else c(v[1]-1,(head(v,-1)+tail(v,-1))/2,tail(v,1)+1)
  for(b in probes) {
    r <- as.bigq(exp(b))
    if(in_set(ss,b)!=(pq_eval_sign(jj,r)>=0 && pq_eval_sign(ll,r)>0)) return(bad("interval sign"))
  }
  list(ok=TRUE,needs_diagnosis=FALSE)
}

gap_probe_check <- function(d,ss,z,truth) {
  if(ss$status=="unavailable") return(!length(ref_events(d)))
  if(ss$status!="constructed") return(FALSE)
  b <- if(is.null(ss$comps)) numeric() else as.numeric(ss$comps[,1:2])
  b <- sort(unique(b[is.finite(b)]))
  p <- unique(c(0,log(truth),b-1e-6,b+1e-6))
  if(any(abs(p)>300)) return(FALSE)
  tv <- ref_score(d,p)$T
  m <- vapply(p,function(x) in_set(ss,x),logical(1))
  keep <- is.finite(tv) & abs(abs(tv)-z)>1e-8
  if(isTRUE(ss$zero_var_point) && length(ss$bhat)) keep <- keep & abs(p-ss$bhat)>1e-9
  all(m[keep]==(abs(tv[keep])<=z))
}
