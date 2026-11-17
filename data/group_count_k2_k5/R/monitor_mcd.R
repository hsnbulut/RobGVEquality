# Instrumentation is external to the byte-identical reference implementation.
# It checks stages/sizes/coverage and records failures, without changing finite statistics or RNG.
monitored_mcd<-function(X_list,B,gamma_MCD,methods_file){
 E<-new.env(parent=globalenv());sys.source(methods_file,E)
 n_i<-vapply(X_list,nrow,integer(1));p<-ncol(X_list[[1]]);k<-length(n_i)
 original_fit<-E$mcd_fit;original_stat<-E$gv_statistic
 tr<-new.env();tr$batch<-0L;tr$group<-0L;tr$calls<-0L;tr$alphas<-numeric();tr$stage<-"not_started"
 tr$permutation_status<-rep(NA,B);tr$events<-list();tr$nonfinite<-0L
 event<-function(message,category){
  tr$events[[length(tr$events)+1L]]<-data.frame(stage=tr$stage,permutation=if(tr$batch>2L)tr$batch-2L else 0L,group=tr$group,category=category,message=message,stringsAsFactors=FALSE)
 }
 E$lapply<-function(X,FUN,...){
  if(identical(FUN,E$mcd_fit)){
   sizes<-vapply(X,nrow,integer(1));dims<-vapply(X,ncol,integer(1))
   if(!identical(sizes,n_i)||any(dims!=p))stop("group size/dimension invariant violated")
   tr$batch<-tr$batch+1L;tr$group<-0L
   tr$stage<-if(tr$batch==1L)"observed_raw" else if(tr$batch==2L)"observed_adjusted" else "permutation"
   if(tr$batch>2L)tr$permutation_status[tr$batch-2L]<-FALSE
  }
  base::lapply(X,FUN,...)
 }
 E$mcd_fit<-function(X,alpha=.75){
  tr$calls<-tr$calls+1L;tr$group<-tr$group+1L;tr$alphas<-c(tr$alphas,alpha)
  if(alpha!=gamma_MCD)stop("MCD coverage mismatch")
  tryCatch({
   if(!all(is.finite(X)))stop("nonfinite MCD input")
   z<-original_fit(X,alpha=alpha)
   if(!all(is.finite(z$scatter))||!is.finite(E$logdet_spd(z$scatter)))stop("singular/non-positive-definite MCD scatter")
   if(!all(is.finite(z$shape))||min(eigen(z$shape,symmetric=TRUE,only.values=TRUE)$values)<=0)stop("invalid MCD shape")
   z
  },error=function(e){event(conditionMessage(e),"fit_error");stop(e)})
 }
 E$gv_statistic<-function(scatter_list,n_i){
  if(!identical(as.integer(n_i),vapply(X_list,nrow,integer(1))))stop("statistic group sizes altered")
  T<-original_stat(scatter_list,n_i)
  if(tr$batch==2L){
   if(!is.finite(T)){event("nonfinite observed statistic","nonfinite_statistic");stop("nonfinite observed statistic")}
  }else if(tr$batch>2L){
   tr$permutation_status[tr$batch-2L]<-is.finite(T)
   if(!is.finite(T)){tr$nonfinite<-tr$nonfinite+1L;event("nonfinite permutation statistic","nonfinite_statistic")}
  }
  T
 }
 warnings<-character()
 ans<-tryCatch(withCallingHandlers(E$robust_permutation_test(X_list,B=B,alpha=gamma_MCD),warning=function(w){warnings<<-unique(c(warnings,conditionMessage(w)));invokeRestart("muffleWarning")}),error=function(e)e)
 events<-if(length(tr$events))do.call(rbind,tr$events) else data.frame(stage=character(),permutation=integer(),group=integer(),category=character(),message=character())
 observed_error<-inherits(ans,"error")&&tr$batch<=2L
 attempted<-sum(!is.na(tr$permutation_status));successful<-sum(tr$permutation_status,na.rm=TRUE);failed<-attempted-successful
 valid<-!inherits(ans,"error")&&is.finite(ans$statistic)&&is.finite(ans$p.value)&&successful>0
 if(!observed_error&&attempted!=B)stop("Unexpected incomplete permutation processing; refusing unreliable counters: ",if(inherits(ans,"error"))conditionMessage(ans) else "unknown")
 if(valid){
  stopifnot(ans$successful==successful,ans$failed==failed,length(ans$permutation.statistics)==B,
    identical(is.finite(ans$permutation.statistics),as.logical(tr$permutation_status)),
    isTRUE(all.equal(ans$p.value,(1+sum(ans$permutation.statistics[is.finite(ans$permutation.statistics)]>=ans$statistic))/(1+successful))))
 }
 list(statistic=if(valid)ans$statistic else NA_real_,p.value=if(valid)ans$p.value else NA_real_,
  valid=valid,error=if(inherits(ans,"error"))conditionMessage(ans) else if(!valid)"invalid statistic or p-value" else "",
  successful=successful,failed=failed,attempted=attempted,observed_failure=observed_error,
  observed_fit_failures=sum(events$stage!="permutation" & events$category=="fit_error"),
  permutation_fit_failures=sum(events$stage=="permutation" & events$category=="fit_error"),
  nonfinite_permutation_statistics=tr$nonfinite,group_fit_calls=tr$calls,
  coverage_min=if(length(tr$alphas))min(tr$alphas) else NA_real_,coverage_max=if(length(tr$alphas))max(tr$alphas) else NA_real_,
  observed_size_checks=min(tr$batch,2L),permutation_size_checks=max(0L,tr$batch-2L),
  warnings=paste(warnings,collapse=" | "),events=events,
  permutation.statistics=if(valid)ans$permutation.statistics else rep(NA_real_,B))
}
