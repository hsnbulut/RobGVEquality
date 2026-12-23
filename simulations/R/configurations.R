# All configurations of the simulation study, with the seeds of their data sets.
# Replication r of a configuration uses set.seed(seed0 + r) and then generates the data and the permutations.
SEED0 <- 20261222L; GAMMA0 <- 0.75
rlaw <- function(n, p, nu) { Z <- matrix(rnorm(n * p), n); if (is.finite(nu)) Z <- Z / sqrt(rchisq(n, nu) / nu); Z }
shape <- function(p,i){ D <- diag(p); if(i>1){ a <- c(1,4,9,16,25)[i]; D[1,1]<-a; D[2,2]<-1/a
   if(i%%2==0){ th <- pi/5; G<-diag(p); G[1:2,1:2]<-c(cos(th),sin(th),-sin(th),cos(th)); D <- G%*%D%*%t(G)} }; D }
contaminate <- function(X,Sig,ct){ if(is.null(ct)) return(X); n<-nrow(X);p<-ncol(X); s<-sqrt(diag(Sig)); m<-floor(ct$eps*n)
  if(ct$type=="cell"){ ij<-sample.int(n*p,floor(ct$eps*n*p)); X[ij]<-X[ij]+ct$M*s[((ij-1L)%/%n)+1L]; return(X)}
  ii<-sample.int(n,m); sh<-switch(ct$type,pos=rep(1,p),mix=rep(c(1,-1),length.out=p),bi=rep(1,p),0)
  if(ct$type%in%c("pos","mix")) X[ii,]<-X[ii,,drop=FALSE]+ct$M*rep(1,m)%o%(sh*s)
  if(ct$type=="bi") X[ii,]<-X[ii,,drop=FALSE]+ct$M*sample(rep(c(-1,1),length.out=m))%o%(sh*s)
  if(ct$type=="scat") X[ii,]<-X[ii,,drop=FALSE]*ct$M
  if(ct$type=="center") X[ii,]<-1e-3*X[ii,,drop=FALSE]
  X }
cfg <- function(id,n,p,a=rep(1,length(n)),g=GAMMA0,nu=rep(Inf,length(n)),ct=NULL,cn=NULL,R=2000L,...) c(list(id=id,n=as.integer(n),p=p,a=a,g=g,nu=nu,ct=ct,cn=cn,R=R),list(...))
gen <- function(cf){ k<-length(cf$n); lapply(seq_len(k),function(i){ S<-cf$a[i]*shape(cf$p,i)
  if(!is.null(cf$cn)){ e<-exp(seq(-.5,.5,length=cf$p)*log(cf$cn)); S<-cf$a[i]*diag(e) }
  X<-rlaw(cf$n[i],cf$p,cf$nu[i])%*%chol(S); contaminate(X,S,if(!is.null(cf$ct)) cf$ct[[as.character(i)]]) }) }
c1 <- function(type,eps,M) list(`1`=list(type=type,eps=eps,M=M)); c2 <- function(...) list(`2`=list(...))
make_configs <- function(fam) { cl <- list(); add <- function(...) cl[[length(cl)+1L]] <<- cfg(...)
if(fam=="contam"){ n<-c(60,60)
  for(e in c(.1,.2)) for(M in c(1,2,3,5,10)) add(sprintf("pos_e%.1f_M%d",e,M),n,5,ct=c1("pos",e,M))
  for(ty in c("mix","bi")) for(M in c(3,10)) add(sprintf("%s_e0.2_M%d",ty,M),n,5,ct=c1(ty,.2,M))
  for(e in c(.1,.2)) add(sprintf("scat_e%.1f_M4",e),n,5,ct=c1("scat",e,4))
  add("center_e0.2",n,5,ct=c1("center",.2,0))
  for(e in c(.01,.02,.05)) add(sprintf("cell_e%.2f_M10",e),n,5,ct=c1("cell",e,10))
  add("both_e0.1_0.1",n,5,ct=c(c1("pos",.1,10),c2(type="mix",eps=.1,M=10)))
  add("both_e0.2_0.1",n,5,ct=c(c1("pos",.2,10),c2(type="mix",eps=.1,M=10)))
  add("both_e0.2_0.2",n,5,ct=c(c1("pos",.2,10),c2(type="pos",eps=.2,M=10)))
  for(e in c(0,.1,.2)) add(sprintf("alt1.5_g1_e%.1f",e),n,5,a=c(1,1.5),ct=if(e>0)c1("pos",e,10))
  for(e in c(.1,.2)) add(sprintf("alt1.5_g2_e%.1f",e),n,5,a=c(1,1.5),ct=c2(type="pos",eps=e,M=10)) }
if(fam=="dim"){ for(p in c(2,10)) for(e in c(0,.1,.2)) { add(sprintf("p%d_null_e%.1f",p,e),c(60,60),p,ct=if(e>0)c1("pos",e,10))
    add(sprintf("p%d_alt1.5_e%.1f",p,e),c(60,60),p,a=c(1,1.5),ct=if(e>0)c1("pos",e,10)) } }
if(fam=="cover"){ for(g in c(.5,.6,.75,.9)) for(e in c(0,.1,.2,.3)) for(a in c(1,1.5)) add(sprintf("g%.2f_e%.1f_a%.1f",g,e,a),c(60,60),5,a=c(1,a),g=g,ct=if(e>0)c1("pos",e,10)) }
if(fam=="groups"){ p<-5; ncp<-12
  for(k in 2:5) for(ds in c("ni60","N240")) { ni<-if(ds=="ni60")60 else 240/k; N<-ni*k; d<-sqrt(2*ncp/(p*N*(1/k)*(1-1/k)))
    for(e in c(0,.2)) { add(sprintf("%s_k%d_null_e%.1f",ds,k,e),rep(ni,k),p,ct=if(e>0)c1("pos",e,10))
      add(sprintf("%s_k%d_alt_e%.1f",ds,k,e),rep(ni,k),p,a=c(1,exp(d),rep(1,max(0,k-2))),ct=if(e>0)c1("pos",e,10)) } } }
if(fam=="stress"){ for(q in list(c(5,12),c(5,20),c(10,25),c(10,40))) for(cn in c(1,1e6)) for(e in c(0,.2)) add(sprintf("p%d_n%d_cn%.0e_e%.1f",q[1],q[2],cn,e),rep(q[2],2),q[1],cn=cn,ct=if(e>0)c1("pos",e,10)) }
if(fam=="exact"){ for(p in c(2,5,10)) for(nn in list(c(30,30),c(30,100),c(30,60,100))) add(sprintf("p%d_n%s",p,paste(nn,collapse="_")),nn,p,R=5000L) }
if(fam=="drift"){ for(n in c(50,100,200,400)) for(e in c(.1,.2)) add(sprintf("n%d_e%.1f",n,e),c(n,n),5,ct=c1("pos",e,10)) }
if(fam=="ell"){ RR<-if(fam=="ell")2000L else 1000L
  for(p in c(2,5)) for(nu in c(3,5,10,Inf)) add(sprintf("p%d_t%s_null",p,format(nu)),c(60,60),p,nu=c(nu,nu),R=RR)
  for(p in c(2,5)) for(nu in c(5,Inf)) add(sprintf("p%d_t%s_alt2",p,format(nu)),c(60,60),p,a=c(1,if(p==2)2 else 1.7),nu=c(nu,nu),R=RR)
  for(p in c(2,5)) add(sprintf("p%d_t5_vs_N",p),c(60,60),p,nu=c(5,Inf),R=RR) }
if(fam=="extra"){ for(p in c(2,5)) for(nu in c(3,5,10)) add(sprintf("p%d_t%d_e0.2",p,nu),c(60,60),p,nu=c(nu,nu),ct=c1("pos",.2,10)); for(p in c(2,5)) for(nu in c(5)) add(sprintf("p%d_t%d_e0.1",p,nu),c(60,60),p,nu=c(nu,nu),ct=c1("pos",.1,10))
    for(e in c(0,.1,.2)) for(M in c(2,3)) if(e>0) add(sprintf("alt1.5_e%.1f_M%d",e,M),c(60,60),5,a=c(1,1.5),ct=c1("pos",e,M)); for(nn in c(100,200)) add(sprintf("t5_n%d",nn),c(nn,nn),5,nu=c(5,5))
    for(e in c(.1,.2)) for(nn in list(c(40,120),c(120,40))) add(sprintf("n%d_%d_e%.1f",nn[1],nn[2],e),nn,5,ct=c1("pos",e,10)); for(ty in c("mix","bi")) add(sprintf("%s_e0.1_M10",ty),c(60,60),5,ct=c1(ty,.1,10))  }
cl }
# One list entry per configuration: family, id, n, p, gamma, R (replications), seed0, generate() and in_paper.
# Entries with in_paper = FALSE (contaminated rows close to or at the centre of the regular data) are not tabulated in the paper;
# they keep their place in the list because the seeds depend on it.
all_configs <- function() { out <- list(); put <- function(...) out[[length(out)+1L]] <<- list(...)
  sc <- read.csv("R/scenarios50.csv", stringsAsFactors = FALSE)
  for (s in seq_len(nrow(sc))) local({ o <- as.list(sc[s, ]); o$effect_group <- 2L; o$contam_group <- if (o$contamination == "row") 1L else NA
    put(family = "arch", id = sprintf("s%02d", s), n = rep(as.integer(o$n_i), o$k), p = o$p, gamma = GAMMA0, R = if (s <= 33) 2000L else 1000L,
        seed0 = 20260926L + 100000L * s, in_paper = TRUE, generate = function() simulate_scenario(o)) })
  for (fam in c("contam","dim","cover","groups","stress","exact","drift","ell","extra")) { cl <- make_configs(fam); fc <- match(fam, c("contam","dim","cover","groups","stress","exact","drift","ell","extra"))
    for (j in seq_along(cl)) local({ cf <- cl[[j]]
      if ((fam=="stress"&&grepl("1e+06",cf$id,fixed=TRUE)&&!grepl("_n20_",cf$id))||(fam=="groups"&&grepl("^N240_k4",cf$id))) return(invisible())
      R <- if((grepl("alt",cf$id)&&fam!="extra")||(fam=="cover"&&any(cf$a!=1))||(fam=="extra"&&!grepl("^n[0-9]+_|^(mix|bi)",cf$id))||max(cf$n)>150||cf$p==10||fam%in%c("groups","stress")) 1000L else 2000L
      sb <- if(fam=="ell") SEED0+100000L*(j+900L) else if(fam=="extra") SEED0+100000L*(1500L+j) else SEED0+100000L*(100L*fc%%700L+j)
      put(family = fam, id = cf$id, n = cf$n, p = as.integer(cf$p), gamma = cf$g, R = R, seed0 = sb,
          in_paper = !(fam=="contam" && grepl("center|_M1$|_M2$", cf$id)) && !(fam=="extra" && grepl("_M2$", cf$id)), generate = function() gen(cf)) }) }
  put(family = "recheck", id = "p10_null_e0.0_new", n = c(60L,60L), p = 10L, gamma = GAMMA0, R = 3000L, seed0 = 770000000L, in_paper = TRUE,
      generate = function() list(matrix(rnorm(600),60), matrix(rnorm(600),60)%*%diag(c(2,.5,rep(1,8)))))
  names(out) <- vapply(out, function(z) paste(z$family, z$id, sep = "/"), ""); out }
