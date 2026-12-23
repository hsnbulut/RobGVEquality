# Quick check: reruns randomly chosen replications of EVERY configuration of the paper and compares each p-value with the stored CSV files.
# RStudio: set the working directory to this folder and run  source("1_quick_check.R")
# Terminal: Rscript 1_quick_check.R 20        (20 = replications per configuration; default 20)
source("R/study.R"); a <- commandArgs(TRUE); m <- if (length(a)) as.integer(a[1]) else 20L; t0 <- Sys.time()
cf <- Filter(function(z) z$in_paper, all_configs()); st <- do.call(rbind, lapply(list.files("results", "^replications_.*csv$", full.names = TRUE), read.csv))
set.seed(1); pick <- lapply(cf, function(z) sort(sample.int(z$R, min(m, z$R)))); v <- c("p_LRT","p_BMLRT","p_P_MCD","p_A_MCD","p_MC_P","p_MC_A","distant_rows"); out <- NULL
for (i in seq_along(cf)) { new <- run_configuration(cf[[i]], pick[[i]]); old <- st[st$family == cf[[i]]$family & st$configuration == cf[[i]]$id, ]; old <- old[match(new$replication, old$replication), ]
  stopifnot(identical(as.numeric(old$seed), as.numeric(new$seed))); d <- abs(as.matrix(new[v]) - as.matrix(old[v]))
  out <- rbind(out, data.frame(family = new$family, configuration = new$configuration, replication = new$replication, d, check.names = FALSE))
  cat(sprintf("%3d/%d %-8s%-24s largest difference %.2g\n", i, length(cf), cf[[i]]$family, cf[[i]]$id, max(d))) }
mt <- as.matrix(read.csv("reference_tables/max_distance.csv")); for (f in list.files(TABLES, "^max_distance")) { k <- as.numeric(regmatches(f, gregexpr("[0-9.]+", sub("\\.rds$", "", f)))[[1]])
  x <- readRDS(file.path(TABLES, f)); y <- mt[mt[, 1] == k[1] & mt[, 2] == k[2] & mt[, 3] == k[3], 5]; if (max(abs(x - y) / y) > 1e-10) cat("reference table differs:", f, max(abs(x - y) / y), "\n") }
write.csv(out, "quick_check_differences.csv", row.names = FALSE)
cat("\nReplications rerun:", nrow(out), "in", length(cf), "configurations\n"); print(data.frame(result = v, identical = colSums(out[v] < 1e-10), of = nrow(out), largest_difference = signif(apply(out[v], 2, max), 3), row.names = NULL))
cat("Minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "with", NC, "cores\n"); print(sessionInfo()$R.version$version.string); print(c(robustbase = as.character(packageVersion("robustbase"))))
