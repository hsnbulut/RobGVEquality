# Deterministic analysis only: no RNG calls, simulation, MCD fits or permutations.
a <- commandArgs(trailingOnly=TRUE)
script <- sub('^--file=', '', grep('^--file=',commandArgs(),value=TRUE)[1])
root <- normalizePath(file.path(dirname(script),'..'))
input <- if(length(a)) normalizePath(a[1]) else file.path(root,'reproducibility','coverage_raw')
out <- file.path(root,'reproducibility','derived');dir.create(out,recursive=TRUE,showWarnings=FALSE)
source_dir <- file.path(root,'reproducibility','source_coverage')
m <- read.csv(file.path(source_dir,'manifest.csv'),stringsAsFactors=FALSE)
s <- read.csv(file.path(source_dir,'summary.csv'),stringsAsFactors=FALSE)
checks <- list(); ck <- function(name,yes,detail='') {checks[[length(checks)+1L]] <<- data.frame(check=name,passed=isTRUE(yes),detail=detail);if(!isTRUE(yes))stop(name,': ',detail)}
wilson <- function(x,n) {z<-qnorm(.975);q<-x/n;den<-1+z*z/n;c((q+z*z/(2*n)-z*sqrt(q*(1-q)/n+z*z/(4*n*n)))/den,(q+z*z/(2*n)+z*sqrt(q*(1-q)/n+z*z/(4*n*n)))/den)}
ck('45 unique cells', nrow(m)==45L && !anyDuplicated(m[c('scenario_id','gamma_MCD')]))
ck('15 scenarios and exactly three gamma values',identical(sort(unique(m$scenario_id)),1:15) && identical(sort(unique(m$gamma_MCD)),c(.6,.75,.9)))
ck('R B alpha Gaussian settings',all(m$R==2000 & m$B==1999 & m$alpha_test==.05 & m$distribution=='normal'))
files <- sort(list.files(input,'^task_[0-9]{4}\\.csv$',full.names=TRUE)); ck('Exactly 45 task CSVs',length(files)==45L)
rows <- vector('list',45);cells <- list();paired <- list();design<-list();covs<-list()
hashcols <- c(methods_md5='gv_methods.R',generator_md5='simulate_data.R',worker_md5='run_coverage_sensitivity.R',common_md5='coverage_common.R')
for(i in seq_len(nrow(m))) {
 z<-m[i,]; d<-read.csv(file.path(input,sprintf('task_%04d.csv',z$task_id)),stringsAsFactors=FALSE,colClasses=c(error='character',warning='character')); d<-d[order(d$replication),]; rows[[i]]<-d
 ck(paste('replication IDs',i),nrow(d)==2000L&&!anyDuplicated(d$replication)&&identical(d$replication,1:2000))
 for(n in c('scenario_id','task_id','source_scenario_id','study','k','p','n_i','delta','epsilon','contamination','magnitude','gamma_MCD','distribution','shape_difference','R','B','alpha_test'))ck(paste('record manifest',i,n),all(d[[n]]==z[[n]]))
 ck(paste('valid outcomes',i),all(d$valid)&!any(d$observed_fit_failed)&!any(d$all_permutations_failed)&all(is.finite(d$mcd_p_value))&all(d$mcd_p_value>=1/2000&d$mcd_p_value<=1)&all(is.finite(d$mcd_statistic))&all(d$mode=='full')&all(d$error==''))
 ck(paste('failure and coverage counters',i),all(d$mcd_successful==1999L & d$mcd_failed==0L & d$permutations_attempted==1999L & d$coverage_calls_min==z$gamma_MCD & d$coverage_calls_max==z$gamma_MCD & d$mcd_fit_calls==(1999L+2L)*z$k))
 ck(paste('recorded seeds',i),all(d$seed==z$base_seed+100000L*z$source_scenario_id+d$replication))
 for(n in names(hashcols))ck(paste('source hash',i,n),all(d[[n]]==unname(tools::md5sum(file.path(source_dir,hashcols[[n]])))))
 x<-sum(d$mcd_p_value<.05);ci<-wilson(x,2000);ss<-s[s$task_id==z$task_id,]
 ck(paste('raw counts agree with full summary',i),nrow(ss)==1L&&ss$rejection_count==x&&ss$valid_replications==2000L&&ss$invalid_replications==0L&&abs(ss$rejection_rate-x/2000)<1e-12&&max(abs(c(ss$ci_lower,ss$ci_upper)-ci))<1e-12&&ss$mcd_successful==sum(d$mcd_successful)&&ss$mcd_failed==0L)
 cells[[i]]<-cbind(z,rejections=x,valid=2000,rate=x/2000,ci_lower=ci[1],ci_upper=ci[2],absolute_deviation_from_005=abs(x/2000-.05),observed_fit_failures=sum(d$observed_fit_failed),invalid=0,permutations_successful=sum(d$mcd_successful),permutations_failed=sum(d$mcd_failed),permutation_failure_rate=0,at_threshold=sum(d$mcd_p_value==.05),warning_count=sum(d$warning!=''))
}
cells<-do.call(rbind,cells);raw<-do.call(rbind,rows)
ck('90000 valid replications',nrow(raw)==90000L&&all(raw$valid));ck('179910000 successful outcomes zero failures',sum(raw$mcd_successful)==179910000&&sum(raw$mcd_failed)==0)
# Audit the retained upstream numeric LaTeX fragment, without executing its scripts.
lt<-readLines(file.path(source_dir,'coverage_sensitivity_full.tex'));lt<-lt[grepl('^(Null|Power|Stability)',lt)]
ck('upstream LaTeX 45 data rows',length(lt)==45L)
for(i in 1:45) {sp<-strsplit(gsub('\\\\','',lt[i]),'&',fixed=TRUE)[[1]];nums<-as.numeric(strsplit(gsub('[^0-9. ]',' ',sp[7]),' +')[[1]]);nums<-nums[is.finite(nums)]; ck(paste('upstream LaTeX numeric row',i),length(nums)==3L&&max(abs(nums-as.numeric(cells[i,c('rate','ci_lower','ci_upper')])))<=.0000500001)}
# Pairing is justified by retained source AND per-row hashes, seeds, design and runtime.
w<-paste(readLines(file.path(source_dir,'run_coverage_sensitivity.R')),collapse='\n');g<-paste(readLines(file.path(source_dir,'simulate_data.R')),collapse='\n')
ck('seed set before gamma-independent generation',grepl('set.seed(seed);calls<-0L',w,fixed=TRUE)&&grepl('X_list<-E$simulate_scenario(s)',w,fixed=TRUE)&&!grepl('gamma|alpha',g))
for(id in 1:15) {
 ix<-which(cells$scenario_id==id); dd<-rows[ix]; base<-dd[[1]]
 for(v in dd[-1])for(n in c('replication','seed','source_scenario_id','R_version','rng_kind','generator_md5','worker_md5','common_md5','methods_md5','rrcov_version','robustbase_version'))ck(paste('paired correspondence',id,n),identical(base[[n]],v[[n]]))
 for(j in list(c(1,2),c(2,3),c(1,3))) {
 lo<-dd[[j[1]]]$mcd_p_value<.05;hi<-dd[[j[2]]]$mcd_p_value<.05
 plus<-sum(hi&!lo);minus<-sum(lo&!hi);D<-as.numeric(hi)-as.numeric(lo)
 # Conservative pointwise >=95% interval for paired difference: two 97.5%
 # Clopper-Pearson intervals, Bonferroni joint coverage then subtraction.
 cp<-function(x,n)c(if(x==0)0 else qbeta(.0125,x,n-x+1),if(x==n)1 else qbeta(.9875,x+1,n-x))
 a<-cp(plus,2000);b<-cp(minus,2000)
 paired[[length(paired)+1L]]<-data.frame(scenario_id=id,study=base$study[1],gamma_low=dd[[j[1]]]$gamma_MCD[1],gamma_high=dd[[j[2]]]$gamma_MCD[1],R=2000,n_high_only=plus,n_low_only=minus,discordant=plus+minus,difference=mean(D),paired_MCSE=sd(D)/sqrt(2000),ci_lower=max(-1,a[1]-b[2]),ci_upper=min(1,a[2]-b[1]),ci_method='Conservative paired difference: Bonferroni two 97.5% exact discordant probability intervals')
 }
 z<-m[m$scenario_id==id,][1,]; mats<-lapply(1:z$k,function(i){Q<-diag(z$p);if(z$shape_difference&&i>1){q<-if(i==2)4 else 9;Q[1,1]<-q;Q[2,2]<-1/q};(if(i==z$effect_group)z$delta else 1)*Q})
 ck(paste('positive definite exact determinants',id),all(vapply(seq_along(mats),function(i)all(eigen(mats[[i]],symmetric=TRUE)$values>0)&&abs(det(mats[[i]])-(if(i==2)z$delta^z$p else 1))<1e-8,TRUE)))
 for(i in seq_along(mats))for(rr in 1:z$p)for(cc in 1:z$p)covs[[length(covs)+1L]]<-data.frame(scenario_id=id,group=i,row=rr,col=cc,covariance=mats[[i]][rr,cc])
 active<-z$contamination!='clean';count<-if(active)floor(z$epsilon*z$n_i) else 0
 z$sample_size_vector<-paste(rep(z$n_i,z$k),collapse=',');z$covariance_diagonals<-paste(vapply(mats,function(M)paste(diag(M),collapse=','),''),collapse=' | ')
 z$applied_magnitude<-if(active)z$magnitude else 0;z$actual_contaminated_rows<-count;z$actual_fraction<-count/z$n_i
 z$shift_vector<-if(active)paste(z$magnitude*sqrt(diag(mats[[1]])),collapse=',') else paste(rep(0,z$p),collapse=',')
 z$means<-paste(rep(0,z$p),collapse=',');z$contaminated_population<-if(active)1 else NA;z$hypothesis<-if(z$study=='power_clean')'Alternative: determinant of group 2 is 2^p' else 'Clean target null: all determinants one'
 z$seed_rule<-'20260923 + 100000 * source_scenario_id + replication';z$paired_data_provenance<-'Retained generation/worker code matches recorded MD5; seeds, runtime, design and IDs coincide across gamma; no data regenerated'
 z$gamma_levels<-'0.60,0.75,0.90';z$task_ids<-paste(m$task_id[m$scenario_id==id],collapse=',');z$gamma_MCD<-NULL;z$task_id<-NULL
 design[[id]]<-z
}
means<-do.call(rbind,lapply(split(cells,list(cells$study,cells$gamma_MCD),drop=TRUE),function(d)data.frame(study=d$study[1],gamma=d$gamma_MCD[1],scenarios=nrow(d),mean=mean(d$rate),minimum=min(d$rate),maximum=max(d$rate),mean_absolute_deviation=mean(abs(d$rate-.05)),min_absolute_deviation=min(abs(d$rate-.05)),max_absolute_deviation=max(abs(d$rate-.05)))))
expected<-list(type1_clean=c(.038,.04475,.049375),power_clean=c(.7425,.831,.883875),contaminated_null=c(.0512142857142857,.0580714285714286,.3395))
for(st in unique(cells$study)) {d<-means[means$study==st,];d<-d[order(d$gamma),];ex<-expected[[if(st=='type1_contaminated')'contaminated_null' else st]];ck(paste('author preliminary means',st),length(ex)==3L&&max(abs(d$mean-ex))<1e-12)}
write.csv(cells,file.path(out,'coverage_45_cells.csv'),row.names=FALSE,na='');write.csv(means,file.path(out,'coverage_means_ranges.csv'),row.names=FALSE)
write.csv(do.call(rbind,design),file.path(out,'coverage_15_scenario_design.csv'),row.names=FALSE,na='');write.csv(do.call(rbind,covs),file.path(out,'coverage_covariance_entries.csv'),row.names=FALSE)
write.csv(do.call(rbind,paired),file.path(out,'coverage_paired_comparisons.csv'),row.names=FALSE)
write.csv(raw[c('scenario_id','gamma_MCD','replication','seed','mcd_p_value')],file.path(out,'paired_replication_outcomes.csv'),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(out,'coverage_validation_checks.csv'),row.names=FALSE)
writeLines(c('PASS: 45 cells; 2000 valid replications per cell; 90000 total; 179910000 successful permutation outcomes; 0 failed; 0 observed-fit failures.',paste('All',length(checks),'independent checks passed.'),paste('p == 0.05 records excluded by strict rule:',sum(raw$mcd_p_value==.05)),paste('Nonempty warning records:',sum(raw$warning!='')),'Identical generated data across gamma are established at source/provenance level, not by regenerating random data; exact observation hashes were not saved. Paired analysis uses matched replication IDs.','Main LRT/BMLRT/MCD results are not changed. No simulations or permutations were run.'),file.path(out,'coverage_validation.txt'))
print(means);print(cells[cells$scenario_id %in% c(13,14),c('scenario_id','gamma_MCD','rejections','rate','ci_lower','ci_upper')]);cat('CHECKS',length(checks),'PASS\n')
