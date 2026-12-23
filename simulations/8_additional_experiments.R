# Additional experiments of the Supplementary Materials (coverage sensitivity, 18 further scenarios, number of groups), P-MCD with the original implementation.
# Rscript 8_additional_experiments.R          reruns 1 replication of each of the 75 configurations and compares it with results/additional
# Rscript 8_additional_experiments.R 5        reruns 5 replications of each; 0 only prints the rejection counts of the stored files
# One replication needs 2000 (or 1000) permutation fits per group, so the complete experiments were run on a cluster.
suppressMessages({library(rrcov); library(parallel)}); RNGkind("Mersenne-Twister","Inversion","Rejection"); a<-commandArgs(TRUE); m<-if(length(a)) as.integer(a[1]) else 1L
if(!exists("NC")) NC<-if(.Platform$OS.type=="windows") 1L else max(1L,detectCores()-2L)
source("R/gv_methods.R"); source("R/simulate_data.R"); rd<-function(f) read.csv(f,stringsAsFactors=FALSE); num<-function(x) as.numeric(strsplit(as.character(x),"|",fixed=TRUE)[[1]])
clean<-function(n,p,S) lapply(seq_along(n),function(g) matrix(rnorm(n[g]*p),n[g])%*%chol(S[[g]])); mat<-function(d,p){ S<-matrix(NA_real_,p,p); S[cbind(d$row,d$col)]<-d$value; S }
cv<-rd("R/additional/coverage_scenarios.csv"); r2<-rd("R/additional/r2_scenarios.csv"); rc<-rd("R/additional/r2_covariances.csv"); ks<-rd("R/additional/k_scenarios.csv"); kc<-rd("R/additional/k_covariances.csv")
gen<-list(coverage_sensitivity=function(t) simulate_scenario(as.list(cv[cv$task_id==t,])),
 additional_18_scenarios=function(t){ s<-r2[r2$task_id==t,]; n<-num(s$n_vector); S<-lapply(strsplit(s$covariance_ids,"|",fixed=TRUE)[[1]],function(i) mat(rc[rc$covariance_id==i,],s$p)); X<-clean(n,s$p,S)
  if(s$n_contaminated>0){ ii<-sample.int(n[1],s$n_contaminated); sg<-if(s$direction=="symmetric_bidirectional") sample(rep(c(-1,1),each=s$n_contaminated/2L)) else rep(1,s$n_contaminated)
   sh<-matrix(0,n[1],s$p); sh[ii,]<-s$magnitude*sg%o%(num(s$direction_vector)*sqrt(diag(S[[1]]))); X[[1]]<-X[[1]]+sh }; X },
 group_count=function(t){ s<-ks[ks$task_id==t,]; n<-num(s$n_vector); S<-lapply(seq_len(s$k),function(g) mat(kc[kc$task_id==t&kc$group==g,],s$p)); X<-clean(n,s$p,S)
  if(s$condition=="contaminated_clean_target_null"){ ii<-sample.int(n[1],s$n_contaminated); X[[1]][ii,]<-sweep(X[[1]][ii,,drop=FALSE],2,s$magnitude*sqrt(diag(S[[1]])),"+") }; X })
for(nm in names(gen)) { d<-rd(sprintf("results/additional/%s.csv",nm)); B<-if(nm=="group_count") 999L else 1999L; cat("\n",nm,"\n",sep="")
 cnt<-do.call(rbind,lapply(sort(unique(d$task_id)),function(t){ q<-d[d$task_id==t,]; data.frame(task_id=t,k=q$k[1],p=q$p[1],coverage=q$gamma_MCD[1],epsilon=q$epsilon[1],replications=nrow(q),MCD=sum(q$mcd_p_value<.05),LRT=if(is.null(q$lrt_p_value)) NA else sum(q$lrt_p_value<.05),BMLRT=if(is.null(q$bmlrt_p_value)) NA else sum(q$bmlrt_p_value<.05)) }))
 if(m<1L) { print(cnt,row.names=FALSE); next }
 set.seed(2); pk<-do.call(rbind,lapply(cnt$task_id,function(t) d[d$task_id==t,][sample.int(sum(d$task_id==t),m),]))
 o<-do.call(rbind,mclapply(seq_len(nrow(pk)),function(i){ q<-pk[i,]; set.seed(q$seed); X<-gen[[nm]](q$task_id); z<-robust_permutation_test(X,B=B,alpha=q$gamma_MCD)
  c(z$statistic-q$mcd_statistic,z$p.value-q$mcd_p_value,if(is.null(q$lrt_p_value)) c(0,0) else c(lrt_test(X)$p.value-q$lrt_p_value,bmlrt_test(X)$p.value-q$bmlrt_p_value)) },mc.cores=NC,mc.preschedule=FALSE))
 cat("replications rerun:",nrow(pk),"\n"); print(data.frame(result=c("MCD statistic","MCD p-value","LRT p-value","BMLRT p-value"),identical=colSums(abs(o)<1e-9),of=nrow(o),largest_difference=signif(apply(abs(o),2,max),3))[if(nm=="coverage_sensitivity") 1:2 else 1:4,],row.names=FALSE) }
