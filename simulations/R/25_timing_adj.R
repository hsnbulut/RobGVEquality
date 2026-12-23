# Single-core time of one permutation analysis (run on an idle machine)
W<-Sys.getenv("GVW"); source(file.path(W,"R/core.R")); source(file.path(W,"R/amcd.R")); L<-parse(file.path(W,"R/17_full.R")); for(e in L) if(is.call(e)&&identical(e[[1]],quote(`<-`))&&deparse(e[[2]])%in%c("stdz","one")) eval(e)
B<-200L; o<-NULL; for(k in 2:5) for(p in c(2,5)) { set.seed(9); X<-lapply(1:k,function(i) matrix(rnorm(60*p),60)); ct<-rep(35,k); r<-c(); for(ns in c(100L,500L)) { NS<-ns
 f1<-function(cc) { Y<-do.call(rbind,X); lab<-rep(1:k,each=60); system.time(for(b in 1:B){ l<-sample(lab); vapply(1:k,function(i) amcd(Y[l==i,],cc,GAMMA0,NS),numeric(3)) })[[3]]*1999/B }; r<-c(r,f1(Inf),f1(ct[1])) }; o<-rbind(o,data.frame(k,p,P100=r[1],A100=r[2],P500=r[3],A500=r[4])) }
print(o,digits=3); saveRDS(o,file.path(W,"results/timing_adj.rds"))
