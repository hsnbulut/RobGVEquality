source(file.path(dirname(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))), 'common.R'))
if(file.exists(pth('manifest','scenarios.csv')))stop('Manifest already exists; it is immutable')
D <- function(p,a)diag(c(a,1/a,rep(1,p-2L)))
rot <- function(p=5L){Q<-diag(p);angles<-c(pi/4,pi/6,pi/5,pi/7)
 for(j in 1:4){G<-diag(p);u<-angles[j];G[c(j,j+1),c(j,j+1)]<-cos(u);G[j,j+1]<- -sin(u);G[j+1,j]<-sin(u);Q<-Q%*%G};Q}
Q<-rot();shape2<-Q%*%D(5,4)%*%t(Q)
stopifnot(max(abs(crossprod(Q)-diag(5)))<1e-12,abs(det(shape2)-1)<1e-10)
rows<-list();cov_rows<-list(); task<-0L
for(condition in c('clean_null','clean_power','contaminated_clean_target_null'))for(k in 2:5){
 task<-task+1L;ns<-rep(60L,k)
 delta<-if(condition=='clean_power')2 else 1
 eps<-if(condition=='contaminated_clean_target_null')0.20 else 0
 mag<-if(eps>0)10 else 0
 S<-lapply(1:k,function(g)if(g==2L)delta*shape2 else diag(5))
 for(g in 1:k){stopifnot(min(eigen(S[[g]],symmetric=TRUE,only.values=TRUE)$values)>0)
  cov_rows[[length(cov_rows)+1L]]<-data.frame(task_id=task,group=g,
    row=rep(1:5,times=5),col=rep(1:5,each=5),value=as.vector(S[[g]])) }
 rows[[task]]<-data.frame(task_id=task,scenario_id=sprintf('K_%02d',task),
  condition=condition,k=k,p=5L,n_vector=paste(ns,collapse='|'),n_total=sum(ns),
  gamma_MCD=.75,alpha_test=.05,rejection_rule='p < 0.05',
  delta=delta,epsilon=eps,magnitude=mag,contamination_group=if(eps>0)1L else 0L,
  n_contaminated=floor(eps*ns[1]),R_planned=1000L,B_planned=999L,
  seed_code=4000L+task,base_seed=20261112L,
  stringsAsFactors=FALSE)
}
m<-do.call(rbind,rows);cv<-do.call(rbind,cov_rows)
for(i in 1:nrow(m)){
 z<-m[i,];ss<-lapply(1:z$k,function(g){r<-cv[cv$task_id==z$task_id&cv$group==g,];T<-matrix(NA_real_,5,5);T[cbind(r$row,r$col)]<-r$value;T})
 targets<-if(z$condition=='clean_power'){v<-rep(1,z$k);v[2]<-z$delta^z$p;v}else rep(1,z$k)
 stopifnot(max(abs(vapply(ss,det,numeric(1))-targets))<1e-8)
}
atomic_csv(m,pth('manifest','scenarios.csv'));atomic_csv(cv,pth('manifest','covariance_matrices.csv'))
cat('Created 12 immutable k-sensitivity scenarios with verified SPD covariance matrices.\n')
