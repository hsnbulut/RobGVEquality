source(file.path(dirname(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))), 'common.R'))
source(pth('R','generate_k.R'));source(pth('R','monitor_mcd.R'))
mode<-arg('mode');settings<-cfg(mode);check_env()
RNGkind('Mersenne-Twister','Inversion','Rejection')
m<-read_manifest();task<-as.integer(arg('task',Sys.getenv('SLURM_ARRAY_TASK_ID','')))
if(is.na(task)||length(task)!=1L||!task %in% m$task_id)stop('Invalid task index')
s<-load_scenario(as.list(m[m$task_id==task,]));N<-unname(settings['R']);B<-unname(settings['B'])
ref<-new.env();sys.source(pth('R','gv_methods.R'),ref)
expected_phi<-ref$najarzadeh_phi(rep(60L,s$k),s$p)
if(!is.finite(expected_phi)||expected_phi<=0)stop('Invalid BMLRT phi for k=',s$k)
# Cache the deterministic Bartlett multiplier: it depends only on (n_i,p),
# which are fixed within each task. This changes no test definition.
orig_phi <- ref$najarzadeh_phi
ref$najarzadeh_phi <- function(n_i,p) {
 if(!identical(as.integer(n_i),as.integer(s$n_i))||p!=s$p)stop('Phi-cache design mismatch')
 expected_phi
}
fileout<-pth('results',mode,paste0(tolower(s$scenario_id),'.csv'))
dir.create(dirname(fileout),recursive=TRUE,showWarnings=FALSE)
lock<-paste0(fileout,'.lock')
if(!dir.create(lock,showWarnings=FALSE))stop('LOCK EXISTS (check for active task): ',lock)
main <- function() {
on.exit(unlink(lock,recursive=TRUE),add=TRUE)
writeLines(c(paste('pid',Sys.getpid()),paste('host',Sys.info()[['nodename']]),paste('mode',mode)),file.path(lock,'owner.txt'))
old<-if(file.exists(fileout))read.csv(fileout,stringsAsFactors=FALSE) else NULL
hashes<-source_hash()
if(!is.null(old)){
 stopifnot(!anyDuplicated(old$replication),all(old$replication %in% 1:N),all(old$B_run==B),all(old$R_run==N))
 for(h in names(hashes))if(!all(old[[h]]==hashes[[h]]))stop('Source changed while resuming: ',h)
}
todo<-setdiff(1:N,if(is.null(old))integer() else old$replication)
rows<-list();safe<-function(expr){tryCatch({x<-force(expr);stopifnot(is.finite(x$statistic),is.finite(x$p.value));x},error=function(e)list(statistic=NA_real_,p.value=NA_real_,phi=NA_real_,error=conditionMessage(e)))}
for(r in todo){
 t0<-proc.time()[3];seed<-as.integer(s$base_seed+100000L*s$seed_code+r)
 set.seed(seed);generated<-generate_k(s);X<-generated$X_list
 sig<-file.path(lock,'sig.bin');con<-file(sig,'wb');serialize(X,con,version=3);close(con)
 data_md5<-unname(tools::md5sum(sig));unlink(sig)
 A<-safe(ref$lrt_test(X));D<-safe(ref$bmlrt_test(X))
 Z<-monitored_mcd(X,B=B,gamma_MCD=s$gamma_MCD,methods_file=pth('R','gv_methods.R'))
 events_rel<-''
 if(nrow(Z$events)){
  events_rel<-sprintf('logs/failures/k_%02d_%s_%04d.csv',task,mode,r)
  ee<-Z$events;ee$replication<-r;ee$task_id<-task;atomic_csv(ee,pth(events_rel))
 }
 z<-data.frame(task_id=task,scenario_id=s$scenario_id,condition=s$condition,
   k=s$k,p=s$p,n_vector=s$n_vector,n_total=s$n_total,gamma_MCD=s$gamma_MCD,
   alpha_test=s$alpha_test,rejection_rule=s$rejection_rule,
   epsilon=s$epsilon,magnitude=s$magnitude,delta=s$delta,
   n_contaminated=s$n_contaminated,contaminated_rows=paste(generated$contaminated_rows,collapse='|'),
   mode=mode,R_run=N,B_run=B,replication=r,seed=seed,data_md5=data_md5,
   lrt_statistic=A$statistic,lrt_p_value=A$p.value,lrt_valid=is.finite(A$p.value),
   bmlrt_statistic=D$statistic,bmlrt_p_value=D$p.value,bmlrt_phi=if(is.null(D$phi))NA_real_ else D$phi,bmlrt_valid=is.finite(D$p.value),
   mcd_statistic=Z$statistic,mcd_p_value=Z$p.value,mcd_valid=Z$valid,
   mcd_successful=Z$successful,mcd_failed=Z$failed,permutations_attempted=Z$attempted,
   observed_failure=Z$observed_failure,observed_fit_failures=Z$observed_fit_failures,
   permutation_fit_failures=Z$permutation_fit_failures,nonfinite_permutation_statistics=Z$nonfinite_permutation_statistics,
   group_fit_calls=Z$group_fit_calls,coverage_min=Z$coverage_min,coverage_max=Z$coverage_max,
   observed_size_checks=Z$observed_size_checks,permutation_size_checks=Z$permutation_size_checks,
   mcd_error=Z$error,warnings=Z$warnings,failure_log=events_rel,
   duration_seconds=unname(proc.time()[3]-t0),
   R_version=as.character(getRversion()),rrcov_version=as.character(packageVersion('rrcov')),
   robustbase_version=as.character(packageVersion('robustbase')),stringsAsFactors=FALSE)
 z<-cbind(z,as.data.frame(as.list(hashes),stringsAsFactors=FALSE))
 rows[[length(rows)+1]]<-z
 if(length(rows)>=5L||r==tail(todo,1)){
  old<-rbind(old,do.call(rbind,rows));rows<-list();old<-old[order(old$replication),]
  stopifnot(!anyDuplicated(old$replication),all(old$seed==s$base_seed+100000L*s$seed_code+old$replication),
            all(old$mcd_successful+old$mcd_failed==old$permutations_attempted),
            all(old$permutation_size_checks==old$permutations_attempted),
            all(abs(old$bmlrt_statistic[old$bmlrt_valid]-old$lrt_statistic[old$bmlrt_valid]*old$bmlrt_phi[old$bmlrt_valid])<1e-8),
            all(abs(old$bmlrt_phi[old$bmlrt_valid]-expected_phi)<1e-10))
  atomic_csv(old,fileout)
  cat(s$scenario_id,mode,nrow(old),'/',N,'\n')
 }
}
if(is.null(old)||nrow(old)!=N)stop('Incomplete task: ',task)
cat('COMPLETE ',s$scenario_id,' ',mode,' rows=',nrow(old),'\n',sep='')
}
main()
