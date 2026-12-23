# Functions of the simulation study. Source this file from the main folder.
if (!file.exists("R/study.R")) stop("Set the working directory to the folder that contains README.md and the folder R.")
suppressMessages({library(robustbase); library(parallel)})
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
source("R/amcd.R"); source("R/simulate_data.R"); source("R/configurations.R"); pe <- new.env(); sys.source("R/gv_methods.R", pe)
B <- 199L; NS <- 100L; DELTA_DET <- 0.01                 # permutations, FastMCD starts, level of the counting cutoff
if (!exists("NC")) NC <- if (.Platform$OS.type == "windows") 1L else max(1L, detectCores() - 2L)   # results do not depend on NC
TABLES <- "reference_tables_new"                         # simulated reference tables are written here and reused
tau_class <- function(X) { S <- crossprod(sweep(X, 2, colMeans(X))) / nrow(X)
  as.numeric(determinant(S)$modulus) / ncol(X) }
# T for a matrix of log determinant-root scales (rows = datasets)
gv_T <- function(tau, n_i, p) { tau <- matrix(tau, ncol = length(n_i)); n <- sum(n_i)
  m <- tau - tau[, 1]
  as.numeric(p * (n * log((exp(m) %*% n_i) / n) - m %*% n_i)) }
mc_p <- function(Tobs, Tref) { Tref <- ifelse(is.finite(Tref), Tref, Inf)
  if (!is.finite(Tobs)) return(1); (1 + sum(Tref >= Tobs)) / (length(Tref) + 1) }

wilson <- function(r, n, z = qnorm(.975)) { ph <- r / n; c0 <- (ph + z^2 / (2 * n)) / (1 + z^2 / n)
  h <- z * sqrt(ph * (1 - ph) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); cbind(lo = c0 - h, hi = c0 + h) }

keep_table <- local({ mem <- new.env(); function(key, f) { if (is.null(mem[[key]])) { file <- file.path(TABLES, paste0(key, ".rds")); dir.create(TABLES, FALSE)
  if (!file.exists(file)) saveRDS(f(), file); assign(key, readRDS(file), mem) }; mem[[key]] } })
# largest distance of 10,000 Gaussian samples, and the counting cutoff
tabc<-function(n,p,g) keep_table(sprintf("max_distance_n%d_p%d_g%.2f",n,p,g),function() unlist(mclapply(1:10000,function(b){set.seed(1.1e9+b+2e4*n+1e6*p+1e4*round(100*g)); x<-amcd(matrix(rnorm(n*p),n),Inf,g,NS,TRUE); if(is.null(x$d2)) NA else max(x$d2)},mc.cores=NC)))
cutc<-function(n,p,g,k) sort(tabc(n,p,g))[ceiling((1-DELTA_DET/k)*10001)]
# log determinant-root scales of 5000 Gaussian samples per group (usual factor, adjusted factor, count) for the companion test
tabr<-function(n,p,g,k) keep_table(sprintf("companion_n%d_p%d_g%.2f_k%d",n,p,g,k),function(){ ct<-cutc(n,p,g,k); r<-do.call(rbind,mclapply(1:(5000L*k),function(b){set.seed(1.4e9+b+3e4*n+1e6*p+1e4*round(100*g)+k); amcd(matrix(rnorm(n*p),n),ct,g,NS)},mc.cores=NC)); array(r,c(5000L,k,3L)) })
stdz<-function(x,f) { p<-ncol(x); E<-eigen(f$adj$C/exp(f$adj$t),symmetric=TRUE); (x-rep(f$adj$m,each=nrow(x)))%*%E$vectors%*%(t(E$vectors)/sqrt(E$values)) }
one<-function(X,g,ct,B) { n<-vapply(X,nrow,1L);p<-ncol(X[[1]]);k<-length(n); f<-lapply(seq_len(k),function(i) amcd(X[[i]],ct[i],g,NS,TRUE)); v<-vapply(f,function(z) z$v,numeric(3)); if(anyNA(v)) return(c(v,NA,NA))
  Y<-do.call(rbind,lapply(seq_len(k),function(i) stdz(X[[i]],f[[i]]))); lab<-rep(seq_len(k),n); N<-sum(n)
  P<-vapply(seq_len(B),function(b){ l<-lab[sample.int(N)]; q<-vapply(seq_len(k),function(i) amcd(Y[l==i,,drop=FALSE],ct[i],g,NS),numeric(3)); c(gv_T(q[1,],n,p),gv_T(q[2,],n,p)) },numeric(2)); structure(c(v,mc_p(gv_T(v[1,],n,p),P[1,]),mc_p(gv_T(v[2,],n,p),P[2,])),perm=cbind(c(gv_T(v[1,],n,p),gv_T(v[2,],n,p)),P)) }
# All p-values for the chosen replications of one configuration
run_configuration <- function(cf, reps = seq_len(cf$R)) { n <- cf$n; p <- cf$p; g <- cf$gamma; k <- length(n); ct <- vapply(n, cutc, 0, p = p, g = g, k = k)
  rf <- vapply(1:k, function(i) c(tabr(n[i],p,g,k)[,i,1:2]), numeric(10000)); F1 <- gv_T(rf[1:5000,],n,p); F2 <- gv_T(rf[5001:10000,],n,p)
  s <- do.call(rbind, mclapply(reps, function(r) { set.seed(cf$seed0 + r); X <- cf$generate(); c(gv_T(vapply(X,tau_class,0),n,p), one(X,g,ct,B)) }, mc.cores = NC))
  tau <- function(j) s[,1+3*(seq_len(k)-1)+j,drop=FALSE]; ph <- pe$najarzadeh_phi(n,p); T1 <- gv_T(tau(1),n,p); T2 <- gv_T(tau(2),n,p); one1 <- function(x) ifelse(is.na(x),1,x)
  data.frame(family = cf$family, configuration = cf$id, replication = reps, seed = cf$seed0 + reps, p_LRT = pchisq(s[,1],k-1,lower.tail=FALSE), p_BMLRT = pchisq(ph*s[,1],k-1,lower.tail=FALSE),
    p_P_MCD = one1(s[,2+3*k]), p_A_MCD = one1(s[,3+3*k]), p_MC_P = vapply(T1,mc_p,0,Tref=F1), p_MC_A = vapply(T2,mc_p,0,Tref=F2), distant_rows = rowSums(tau(3))) }
