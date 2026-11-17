source(file.path(dirname(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))), 'common.R'))
mode<-arg('mode');settings<-cfg(mode);m<-read_manifest()
N<-as.integer(settings['R']);B<-as.integer(settings['B']);rows<-list();checks<-list();count<-0L
hashes<-source_hash()
for(i in seq_len(nrow(m))){
 s<-m[i,];f<-pth('results',mode,paste0(tolower(s$scenario_id),'.csv'))
 if(!file.exists(f))stop('Missing scenario file: ',f)
 d<-read.csv(f,stringsAsFactors=FALSE);if(nrow(d)!=N)stop('Wrong row count ',f)
 stopifnot(identical(sort(d$replication),seq_len(N)),!anyDuplicated(d$replication),
   all(d$task_id==s$task_id),all(d$k==s$k),all(d$B_run==B),all(d$R_run==N),
   all(d$seed==s$base_seed+100000L*s$seed_code+d$replication),
   all(d$permutations_attempted %in% c(0L,B)),
   all(d$mcd_successful+d$mcd_failed==d$permutations_attempted),
   all(d$permutation_size_checks==d$permutations_attempted),
   all(d$mcd_p_value[d$mcd_valid]>=1/(1+d$mcd_successful[d$mcd_valid])-1e-12))
 for(h in names(hashes))stopifnot(all(d[[h]]==hashes[[h]]))
 for(method in c('lrt','bmlrt','mcd')){
  pv<-d[[paste0(method,'_p_value')]];valid<-d[[paste0(method,'_valid')]]
  stopifnot(all(is.finite(pv[valid])),all(is.na(pv[!valid])),all(pv[valid]>=0 & pv[valid]<=1))
  if(method!='mcd'){
    st<-d[[paste0(method,'_statistic')]];stopifnot(max(abs(pv[valid]-pchisq(st[valid],df=s$k-1,lower.tail=FALSE)))<1e-9)
  }
  n<-sum(valid);r<-sum(pv[valid] < s$alpha_test);CI<-wilson(r,n)
  rows[[length(rows)+1L]]<-data.frame(scenario_id=s$scenario_id,k=s$k,condition=s$condition,
    n_vector=s$n_vector,n_total=s$n_total,method=toupper(method),R=N,B=B,
    valid=n,invalid=N-n,rejections=r,rate=if(n)r/n else NA_real_,
    ci_lower=CI[1],ci_upper=CI[2],p_eq_alpha=sum(pv[valid]==s$alpha_test),
    invalid_as_nonreject=r/N,invalid_as_reject=(r+N-n)/N,
    successful_permutations=if(method=='mcd')sum(d$mcd_successful) else NA_real_,
    failed_permutations=if(method=='mcd')sum(d$mcd_failed) else NA_real_,
    observed_failures=if(method=='mcd')sum(d$observed_failure) else NA_real_,
    median_seconds=median(d$duration_seconds),total_seconds=sum(d$duration_seconds))
 }
 count<-count+N
}
S<-do.call(rbind,rows);dest<-pth('summaries',mode)
# Gate the full experiment: if any smoke/pilot fit or permutation failed, inspect first.
if(mode!='full' && (any(S$invalid>0) || any(S$failed_permutations[S$method=='MCD']>0))) {
 stop('Smoke/pilot detected invalid analyses or permutation failures. Full array must NOT start automatically; inspect logs and failure records.')
}
atomic_csv(S,file.path(dest,'summary_all.csv'))
A<-S[S$method=='MCD',]
lines<-c(paste('# K sensitivity —',toupper(mode)),
  paste('12 scenarios;',count,'replication records; R=',N,' B=',B,' strict p < 0.05.'),
  'These are empirical rejection rates; no permutation exactness proof.',
  'N_total=60*k varies with k; group 1 contamination and group 2 signal remain fixed.',
  'Contaminated-null rates concern the original clean target, not the observed mixture null.',
  '', '| k | Condition | MCD Reject/valid | Rate | Wilson 95% | Failed perms | Median sec/rep |',
  '|---:|---|---:|---:|---|---:|---:|')
for(i in seq_len(nrow(A))){z<-A[i,];lines<-c(lines,sprintf('| %d | %s | %d/%d | %.4f | [%.4f, %.4f] | %.0f | %.2f |',
 z$k,z$condition,z$rejections,z$valid,z$rate,z$ci_lower,z$ci_upper,z$failed_permutations,z$median_seconds))}
writeLines(lines,file.path(dest,'summary_tables.md'))
writeLines(c(paste('STATUS: All',count,'rows verified; 12 scenario CSVs complete.'),
 paste('Total MCD successful permutations:',sum(A$successful_permutations)),
 paste('Total MCD failed permutations:',sum(A$failed_permutations)),
 paste('Observed failures:',sum(A$observed_failures)),
 'Conditional-on-validity rates require caution if observed fitting fails.',
 'Unadjusted pointwise Wilson intervals do not establish exact or asymptotic validity.'),file.path(dest,'summary_audit.txt'))
cat('SUMMARY COMPLETE mode=',mode,' rows=',count,' successful=',sum(A$successful_permutations),' failed=',sum(A$failed_permutations),'\n',sep='')
