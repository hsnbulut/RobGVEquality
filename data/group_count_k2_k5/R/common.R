# No random draws are made during source/manifest validation.
argv <- commandArgs(trailingOnly=TRUE)
arg <- function(k, default=NULL) {
  x <- grep(paste0('^--', k, '='), argv, value=TRUE)
  if (length(x)>1L) stop('Duplicate argument: ',k)
  if (length(x)==1L) sub(paste0('^--',k,'='),'',x) else default
}
sfile <- grep('^--file=',commandArgs(),value=TRUE)
if (length(sfile)!=1L) stop('Run with Rscript')
root <- normalizePath(file.path(dirname(sub('^--file=','',sfile)), '..'),mustWork=TRUE)
pth <- function(...) file.path(root,...)
cfg <- function(mode) {
 if(is.null(mode) || !mode %in% c('smoke','pilot','full')) stop('mode must be smoke, pilot or full')
 switch(mode, smoke=c(R=2L,B=9L), pilot=c(R=5L,B=99L), full=c(R=1000L,B=999L))
}
read_manifest <- function() {
 m <- read.csv(pth('manifest','scenarios.csv'),stringsAsFactors=FALSE)
 stopifnot(nrow(m)==12L, identical(m$task_id,1:12),
           identical(sort(unique(m$k)),2:5),all(m$p==5L),all(m$gamma_MCD==.75),
           all(m$R_planned==1000L),all(m$B_planned==999L),
           all(m$alpha_test==.05),all(m$rejection_rule=='p < 0.05'),
           all(table(m$condition)==4L))
 m
}
source_hash <- function() {
 files <- c('R/common.R','R/gv_methods.R','R/monitor_mcd.R','R/build_manifest.R',
            'R/generate_k.R','R/run_worker.R','R/summarize_results.R','manifest/scenarios.csv',
            'manifest/covariance_matrices.csv')
 setNames(as.character(tools::md5sum(pth(files))),paste0('hash_',gsub('[^[:alnum:]]','_',files)))
}
wilson <- function(x,n) {
 if(n<=0)return(c(NA_real_,NA_real_))
 z<-qnorm(.975);p<-x/n;d<-1+z^2/n
 c((p+z^2/(2*n)-z*sqrt(p*(1-p)/n+z^2/(4*n^2)))/d,
   (p+z^2/(2*n)+z*sqrt(p*(1-p)/n+z^2/(4*n^2)))/d)
}
atomic_csv <- function(x,f) {
 dir.create(dirname(f),recursive=TRUE,showWarnings=FALSE)
 tmp <- paste0(f,'.tmp.',Sys.getpid())
 on.exit(if(file.exists(tmp))unlink(tmp),add=TRUE)
 write.csv(x,tmp,row.names=FALSE,na='',fileEncoding='UTF-8')
 if(!file.rename(tmp,f))stop('Failed atomic rename: ',f)
}
check_env <- function() {
 if(as.character(getRversion())!='4.5.2')stop('Expected TRUBA R 4.5.2')
 if(!requireNamespace('rrcov',quietly=TRUE))stop('rrcov missing')
 if(!requireNamespace('robustbase',quietly=TRUE))stop('robustbase missing')
}
