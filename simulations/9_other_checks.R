# Smaller checks quoted in the paper: (a) asymptotic variance and drift of the determinant root, (b) repeated runs for the perturbed crab data, (c) computing times.
# Rscript 9_other_checks.R          runs (a) and (b);   Rscript 9_other_checks.R time   also runs (c). Times depend on the computer.
source("R/study.R"); source("R/limits.R"); source("R/gv_perm_test.R"); dir.create("results_new", FALSE); a <- commandArgs(TRUE)
p<-5; R<-1200; n<-1000; g<-.h(n,p,.75)/n
r<-do.call(rbind,mclapply(c(0,.1,.2),function(e){ set.seed(77+100*e); m<-n*e; ct<-qchisq(1-.01/n,p); s<-t(vapply(seq_len(R),function(r){ X<-matrix(rnorm(n*p),n); if(m) X[seq_len(m),]<-X[seq_len(m),]+200; amcd(X,ct,.75,100L)},numeric(3)))
 k<-.beta(g/(1-e),p)/.beta(g,p); qw<-qchisq(.975,p); b<-pchisq(k*qw,p+2)/pchisq(k*qw,p)/.bw(p)
 data.frame(epsilon=e,variance_simulated=n*var(s[,2])*p/2,standard_error=n*var(s[,2])*p/2*sqrt(2/R),variance_theory=cgp(.75/(1-e),p)/(1-e),mean_adjusted=mean(s[,2]),drift_usual=mean(s[,1]),drift_theory=log(b),count_error=mean(s[,3])-m) },mc.cores=NC)); print(r,digits=4); write.csv(r,"results_new/check_limits.csv",row.names=FALSE)
data(crabs, package = "MASS"); g <- paste0(crabs$sp, crabs$sex); keep <- g %in% c("BM","BF","OM"); X <- as.matrix(crabs[keep, c("FL","RW","CL","CW","BD")]); g <- g[keep]
bm <- which(g == "BM"); set.seed(20260927); ii <- c(11,20,38,47,44); X[bm[ii],] <- sweep(X[bm[ii],], 2, 10*apply(X[bm,], 2, sd), "+")
q<-data.frame(seed=1:20,p_A_MCD=vapply(1:20,function(s) gv_perm_test(X,g,B=1999,seed=s,cores=NC)$p.value,0)); print(range(q$p_A_MCD)); write.csv(q,"results_new/check_crabs_repeated_runs.csv",row.names=FALSE)
if (length(a)) { B<-200L; o<-NULL; for(k in 2:5) for(p in c(2,5)) { set.seed(9); X<-lapply(1:k,function(i) matrix(rnorm(60*p),60)); ct<-rep(35,k); r<-c(); for(ns in c(100L,500L)) { f1<-function(cc) { Y<-do.call(rbind,X); lab<-rep(1:k,each=60); system.time(for(b in 1:B){ l<-sample(lab); vapply(1:k,function(i) amcd(Y[l==i,],cc,GAMMA0,ns),numeric(3)) })[[3]]*1999/B }; r<-c(r,f1(Inf),f1(ct[1])) }; o<-rbind(o,data.frame(k,p,P100=r[1],A100=r[2],P500=r[3],A500=r[4])) }
 print(o,digits=3); write.csv(o,"results_new/timing.csv",row.names=FALSE) }
