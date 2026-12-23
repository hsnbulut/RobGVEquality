# New experiments. Usage: Rscript 03_new.R <family> ; output results/new_<family>.rds + .log
W <- Sys.getenv("GVW"); source(file.path(W,"R/core.R"))
pe <- new.env(); sys.source(file.path(W,"R/archive_gv_methods.R"), pe)
fam <- commandArgs(TRUE)[1]; SEED0 <- 20261222L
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
cl <- list(); add <- function(...) cl[[length(cl)+1L]] <<- cfg(...)
MMC <- NULL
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
if(fam%in%c("ell","ellperm")){ RR<-if(fam=="ell")2000L else 1000L
  for(p in c(2,5)) for(nu in c(3,5,10,Inf)) add(sprintf("p%d_t%s_null",p,format(nu)),c(60,60),p,nu=c(nu,nu),R=RR)
  for(p in c(2,5)) for(nu in c(5,Inf)) add(sprintf("p%d_t%s_alt2",p,format(nu)),c(60,60),p,a=c(1,if(p==2)2 else 1.7),nu=c(nu,nu),R=RR)
  for(p in c(2,5)) add(sprintf("p%d_t5_vs_N",p),c(60,60),p,nu=c(5,Inf),R=RR) }
perm_p <- function(X,B=199L,g=GAMMA0){ n<-vapply(X,nrow,1L);p<-ncol(X[[1]])
  Y<-do.call(rbind,lapply(X,function(x){f<-suppressWarnings(covMcd(x,alpha=g,names=FALSE)); a<-exp(as.numeric(determinant(f$cov)$modulus)/p); e<-eigen(f$cov/a,symmetric=TRUE)
    sweep(x,2,f$center)%*%e$vectors%*%diag(1/sqrt(e$values),p)%*%t(e$vectors)})); lab<-rep(seq_along(n),n)
  tt<-function(l) gv_T(vapply(seq_along(n),function(i) mcd_fit2(Y[l==i,,drop=FALSE],g)$tau,0),n,p)
  T0<-tt(lab); T<-replicate(B,tt(sample(lab))); ok<-is.finite(T); (1+sum(T[ok]>=T0))/(1+sum(ok)) }
out <- lapply(seq_along(cl),function(j){ cf<-cl[[j]]; t0<-Sys.time(); k<-length(cf$n); p<-cf$p; km<-max(2L,k)
  if(fam=="ellperm"){ pv<-unlist(mclapply(seq_len(cf$R),function(r){set.seed(SEED0+100000L*(j+900L)+r); perm_p(gen(cf))},mc.cores=NC)); d<-data.frame(id=cf$id,rep=seq_len(cf$R),PERM=pv) } else {
  fc<-match(fam,c("contam","dim","cover","groups","stress","exact","drift","ell")); if(fam=="ell") fc<-8L
  cuts<-vapply(cf$n,cutoff,0,p=p,gamma=cf$g,k=k,kmax=km)
  st<-mclapply(seq_len(cf$R),function(r){ set.seed(if(fam=="ell") SEED0+100000L*(j+900L)+r else SEED0+100000L*(100L*fc%%700L+j)+r); X<-gen(cf); a<-stage1(X,cf$g,cuts); a$keep<-NULL; a },mc.cores=NC)
  n2<-t(matrix(vapply(st,function(a) as.integer(a$n2),integer(k)),k)); need<-sort(unique(as.vector(n2))); nmin<-2L*p+1L
  for(nn in need[need>=nmin]) null_tab(nn,p,cf$g,kmax=km)
  tc<-vapply(st,function(a) gv_T(a$tauc,cf$n,p),0); ph<-pe$najarzadeh_phi(cf$n,p); ok2<-apply(n2,1,min)>=nmin
  sm<-function(tn,ty) vapply(seq_along(st),function(r) if(ok2[r]) mc_p(gv_T(st[[r]][[tn]],n2[r,],p),ref_T(n2[r,],p,cf$g,ty,km)) else 1,0)
  Tm<-vapply(st,function(a) gv_T(a$tau,cf$n,p),0)
  d<-data.frame(id=cf$id,rep=seq_len(cf$R),LRT=pchisq(tc,k-1,lower.tail=FALSE),BMLRT=pchisq(ph*tc,k-1,lower.tail=FALSE),
    LRTx=vapply(tc,mc_p,0,Tref=ref_T(cf$n,p,cf$g,"cls",km)),MCDx=vapply(Tm,mc_p,0,Tref=ref_T(cf$n,p,cf$g,"mcd",km)),
    SMCD=sm("tau2","mcd"),SLRT=sm("tau2c","cls"),ndel=rowSums(-sweep(n2,2,cf$n)),del1=cf$n[1]-n2[,1],fail=!is.finite(Tm),small=!ok2)
  if(fam=="ell"){ grid<-c(3,5,10,30,Inf); pm<-vapply(grid,function(v){ tb<-if(is.finite(v)) null_tab(cf$n[1],p,cf$g,nu=v)$tau else null_tab(cf$n[1],p,cf$g)$tau
      vapply(Tm,mc_p,0,Tref=gv_T(tb,cf$n,p))},numeric(cf$R)); d$MMC<-apply(pm,1,max) } }
  mt<-intersect(c("LRT","BMLRT","LRTx","MCDx","SMCD","SLRT","MMC","PERM"),names(d))
  cat(sprintf("%-22s",cf$id),sprintf("%s=%.4f",mt,colMeans(d[mt]<.05)),if(!is.null(d$ndel))sprintf("del=%.2f fail=%d small=%d",mean(d$ndel),sum(d$fail),sum(d$small)),round(as.numeric(Sys.time()-t0,units="secs")),"s\n"); d })
attr(out,"cfg")<-cl; saveRDS(out,file.path(W,"results",sprintf("new_%s.rds",fam)))
