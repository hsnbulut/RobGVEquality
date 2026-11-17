load_scenario <- function(s) {
 ns<-as.integer(strsplit(s$n_vector,'|',fixed=TRUE)[[1]])
 covs<-read.csv(pth('manifest','covariance_matrices.csv'))
 s$n_i<-ns;s$covariances<-lapply(1:s$k,function(g){
  d<-covs[covs$task_id==s$task_id & covs$group==g,];Z<-matrix(NA_real_,s$p,s$p)
  Z[cbind(d$row,d$col)]<-d$value
  stopifnot(all(is.finite(Z)),max(abs(Z-t(Z)))<1e-12,
            min(eigen(Z,symmetric=TRUE,only.values=TRUE)$values)>0)
  Z
 });s
}
generate_k <- function(s) {
 clean<-lapply(1:s$k,function(g){n<-s$n_i[g];Z<-matrix(rnorm(n*s$p),n,s$p);
                                     Z%*%chol(s$covariances[[g]])})
 X<-clean;rows<-integer()
 if(s$condition=='contaminated_clean_target_null'){
  rows<-sample.int(s$n_i[1],s$n_contaminated)
  shifts<-s$magnitude*sqrt(diag(s$covariances[[1]]))
  X[[1]][rows,]<-sweep(X[[1]][rows,,drop=FALSE],2,shifts,'+')
 }
 list(X_list=X,contaminated_rows=rows)
}
