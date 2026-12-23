W<-Sys.getenv("GVW"); source(file.path(W,"../gv_perm_test.R")); suppressMessages(library(rrcov)); pe<-new.env(); sys.source(file.path(W,"R/archive_gv_methods.R"),pe)
data(crabs,package="MASS"); g<-paste0(crabs$sp,crabs$sex); keep<-g%in%c("BM","BF","OM"); X<-as.matrix(crabs[keep,c("FL","RW","CL","CW","BD")]); g<-g[keep]
Xc<-X; bm<-which(g=="BM"); set.seed(20260927); ii<-c(11,20,38,47,44); Xc[bm[ii],]<-sweep(X[bm[ii],],2,10*apply(X[bm,],2,sd),"+")
data(hemophilia,package="rrcov"); data(diabetes,package="rrcov")
sets<-list(crabs=list(X,g),crabs_perturbed=list(Xc,g),hemophilia=list(as.matrix(hemophilia[,1:2]),hemophilia[,3]),diabetes=list(as.matrix(diabetes[,c("glucose","insulin","sspg")]),diabetes$group))
nc<-as.integer(Sys.getenv("GVNC","2")); out<-lapply(names(sets),function(nm){ s<-sets[[nm]]; L<-lapply(split(as.data.frame(s[[1]]),s[[2]]),as.matrix); cat("=====",nm,"n",sapply(L,nrow),"p",ncol(s[[1]]),"\n")
 l<-pe$lrt_test(L); b<-pe$bmlrt_test(L); a<-gv_perm_test(s[[1]],s[[2]],B=4999,Bcut=4999,companion=TRUE,seed=20261223,cores=nc); u<-gv_perm_test(s[[1]],s[[2]],B=4999,delta=1e-9,seed=20261223,cores=nc) # delta=1e-9: cutoff is infinite, i.e. the usual factor
 cat("LRT",l$p.value,"BMLRT",b$p.value,"P-MCD",u$p.value,"A-MCD",a$p.value,"MC-A",a$p.companion,"count",a$count,"cut",a$cutoff,"failed",a$failed,u$failed,"\n"); print(a$pairs,digits=4); print(a$distant); list(LRT=l,BMLRT=b,A=a,P=u) })
names(out)<-names(sets); saveRDS(out,file.path(W,"results/realdata_adj.rds"))
