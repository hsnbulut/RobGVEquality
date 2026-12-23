# Count-adjusted reweighted MCD (one stage, no row removed) and the adjusted permutation test.
suppressMessages({library(robustbase); library(parallel)})
.bw <- function(p) pchisq(qchisq(.975,p),p+2)/.975
.beta <- function(a,p) if(a>=1) 1 else pchisq(qchisq(a,p),p+2)/a
.h <- function(n,p,g) as.integer(h.alpha.n(g,n,p))
.fac <- local({ e<-new.env(hash=TRUE); function(n,p,N,h,g) { key<-paste(n,p,N,h,g); v<-e[[key]]; if(!is.null(v)) return(v)
  a <- if(N==n) g else { ms<-(N+p+1L)%/%2L; if(N<=ms) 1 else min(1,max(.5,(h-2*ms+N)/(2*(N-ms)))) }  # coverage whose subset size at N is h, used only in the finite-sample correction
  v <- c(raw=1/.beta(h/N,p)*.MCDcnp2(p,N,a), rew=1/.bw(p)*.MCDcnp2.rew(p,N,a)); e[[key]]<-v; v } })
# covMcd omits the second factor when no row is down-weighted; the first value reproduces this, the adjusted estimator always applies the factor.
# returns tau of the usual reweighted MCD, tau of the adjusted MCD, number of distant rows, and optionally centre/scatter
amcd <- function(X, ct, g=.75, nsamp=500L, full=FALSE) { n<-nrow(X);p<-ncol(X);h<-.h(n,p,g); bad<-c(NA_real_,NA_real_,NA_real_)
  f <- tryCatch(robustbase:::.fastmcd(X,h,nsamp,300L,5L),error=function(e) NULL)
  if(is.null(f)||f$exactfit!=0L) return(if(full) list(v=bad) else bad)
  s <- sort(as.integer(f$best)); S<-X[s,,drop=FALSE]; m<-.colMeans(S,h,p); U<-crossprod(S-rep(m,each=h))/(h-1); tX<-t(X); R<-tryCatch(chol(U),error=function(e) NULL); if(is.null(R)) return(if(full) list(v=bad) else bad)
  d0 <- .colSums(backsolve(R,tX-m,transpose=TRUE)^2,p,n); qw<-qchisq(.975,p)
  rew <- function(N) { fc<-.fac(n,p,N,h,g); w<-d0/fc[[1]]<=qw; nw<-sum(w); A<-X[w,,drop=FALSE]; mm<-.colMeans(A,nw,p); C<-crossprod(A-rep(mm,each=nw))/(nw-1)*fc[[2]]; r<-tryCatch(chol(C),error=function(e) NULL); if(is.null(r)) NULL else list(m=mm,C=C,R=r,t=2*sum(log(diag(r)))/p,q=if(nw==n) log(fc[[2]]) else 0) }
  a <- rew(n); if(is.null(a)) return(if(full) list(v=bad) else bad)
  d2 <- .colSums(backsolve(a$R,tX-a$m,transpose=TRUE)^2,p,n); mh<-min(n-h,sum(d2>ct)); b<-if(mh==0) a else rew(n-mh); v<-c(a$t-a$q,if(is.null(b)) NA else b$t,mh)
  if(full) list(v=v,std=a,adj=b,d2=d2) else v }
