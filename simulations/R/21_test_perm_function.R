# Regression tests of gv_perm_test(): agreement with the simulation code, core independence, affine invariance, failure rule.
W<-Sys.getenv("GVW"); source(file.path(W,"../gv_perm_test.R")); source(file.path(W,"R/amcd.R"))
set.seed(5); X<-matrix(rnorm(90*3),90); g<-rep(1:3,each=30); X[1:5,]<-X[1:5,]+10
a<-gv_perm_test(X,g,B=99,Bcut=399,seed=3,companion=TRUE); b<-gv_perm_test(X,g,B=99,Bcut=399,seed=3,cores=2,companion=TRUE); stopifnot(identical(a,b)); print(a[c("p.value","count","distant","p.companion")])
A<-matrix(c(3,1,.5,.7,2,1,0,1,1),3); A<-A/abs(det(A))^(1/3); Y<-X; Y[g==2,]<-sweep(X[g==2,]%*%t(A),2,c(9,-4,1),"+"); d<-gv_perm_test(Y,g,B=99,Bcut=399,seed=3); stopifnot(abs(a$statistic-d$statistic)<1e-8) # the p-value may change slightly: the symmetric root in the standardization is unique only up to a rotation per group
set.seed(1); Z<-matrix(rnorm(80),40); Z[1:20,2]<-Z[1:20,1]; stopifnot(suppressWarnings(gv_perm_test(Z,rep(1:2,each=20),B=19,Bcut=199))$p.value==1); cat("all checks passed\n")
# direct agreement of the log scales with the simulation code
Z<-matrix(rnorm(60*5),60); Z[1:9,]<-Z[1:9,]+8; r<-gv_perm_test(rbind(Z,matrix(rnorm(300),60)),rep(1:2,each=60),B=19,Bcut=399,seed=8); mx<-max(sapply(1:20,function(s){set.seed(s); amcd(Z,r$cutoff[1],nsamp=500L)[2]})); cat("log scale:",r$log_gv[1]/5,mx,"count",r$count,"\n")
