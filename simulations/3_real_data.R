# Real data analyses (Section 4). Writes results_new/realdata_*.csv and compares them with results/.
source("R/study.R"); source("R/gv_perm_test.R"); dir.create("results_new", FALSE); suppressMessages(library(rrcov))
data(crabs, package = "MASS"); g <- paste0(crabs$sp, crabs$sex); keep <- g %in% c("BM","BF","OM"); X <- as.matrix(crabs[keep, c("FL","RW","CL","CW","BD")]); g <- g[keep]
Xc <- X; bm <- which(g == "BM"); set.seed(20260927); ii <- c(11,20,38,47,44); Xc[bm[ii],] <- sweep(X[bm[ii],], 2, 10*apply(X[bm,], 2, sd), "+")
data(hemophilia, package = "rrcov"); data(diabetes, package = "rrcov")
sets <- list(crabs = list(X, g), crabs_perturbed = list(Xc, g), hemophilia = list(as.matrix(hemophilia[,1:2]), hemophilia[,3]), diabetes = list(as.matrix(diabetes[,c("glucose","insulin","sspg")]), diabetes$group))
split1 <- function(s) lapply(split(as.data.frame(s[[1]]), s[[2]]), as.matrix)
# user function: cutoffs, counts, companion test (MC-A) and pairwise intervals, 4999 draws
A <- lapply(sets, function(s) gv_perm_test(s[[1]], s[[2]], B = 4999, Bcut = 4999, companion = TRUE, seed = 20261223, cores = NC))
# P-MCD and A-MCD with 19,999 permutations and 500 FastMCD starts
NS <- 500L
L <- mclapply(names(sets), function(nm) { set.seed(20261223); one(split1(sets[[nm]]), GAMMA0, A[[nm]]$cutoff, 19999L) }, mc.cores = min(NC, 4L)); names(L) <- names(sets)
pv <- do.call(rbind, lapply(names(sets), function(nm) { x <- split1(sets[[nm]]); r <- L[[nm]]; k <- length(x)
  data.frame(data = nm, test = c("LRT","BMLRT","P-MCD","A-MCD","MC-A","A-MCD (4999)"), p_value = c(pe$lrt_test(x)$p.value, pe$bmlrt_test(x)$p.value, r[3*k+1:2], A[[nm]]$p.companion, A[[nm]]$p.value)) }))
gr <- do.call(rbind, lapply(names(sets), function(nm) { a <- A[[nm]]; data.frame(data = nm, group = names(a$n), n = as.integer(a$n), cutoff = as.numeric(a$cutoff), distant_rows = as.numeric(a$count), log_gv = as.numeric(a$log_gv), rows_counted = vapply(a$distant, paste, "", collapse = " ")) }))
pr <- do.call(rbind, lapply(names(sets), function(nm) data.frame(data = nm, A[[nm]]$pairs)))
ps <- do.call(rbind, lapply(names(sets), function(nm) data.frame(data = nm, permutation = 0:19999, T_P_MCD = attr(L[[nm]],"perm")[1,], T_A_MCD = attr(L[[nm]],"perm")[2,])))
o <- list(realdata_p_values = pv, realdata_groups = gr, realdata_pairs = pr, realdata_permutation_statistics = ps)
for (nm in names(o)) write.csv(o[[nm]], sprintf("results_new/%s.csv", nm), row.names = FALSE)
for (nm in names(sets)) write.csv(data.frame(sets[[nm]][[1]], group = sets[[nm]][[2]]), sprintf("results_new/data_%s.csv", nm), row.names = FALSE)
print(pv, digits = 5); print(gr); print(pr, digits = 4)
for (nm in names(o)) if (file.exists(f <- sprintf("results/%s.csv", nm))) cat(nm, "compared with the stored file:", if (isTRUE(z <- all.equal(read.csv(f), read.csv(sprintf("results_new/%s.csv", nm)), tolerance = 1e-10))) "identical" else z, "\n")
