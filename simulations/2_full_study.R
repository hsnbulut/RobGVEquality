# Full simulation study. Results go to results_new/, one CSV file per configuration; finished configurations are skipped, so the script can be stopped and restarted.
# Terminal: Rscript 2_full_study.R            all families
#           Rscript 2_full_study.R contam ell only these families (arch contam dim cover groups stress exact drift ell extra recheck)
source("R/study.R"); a <- commandArgs(TRUE); dir.create("results_new", FALSE)
for (z in Filter(function(z) z$in_paper && (!length(a) || z$family %in% a), all_configs())) { f <- file.path("results_new", sprintf("%s__%s.csv", z$family, z$id)); if (file.exists(f)) next
  t0 <- Sys.time(); d <- run_configuration(z); write.csv(d, paste0(f, ".part"), row.names = FALSE); file.rename(paste0(f, ".part"), f)
  cat(sprintf("%-8s%-24s", z$family, z$id), sprintf("%s=%.4f", sub("p_", "", names(d)[5:10]), colMeans(d[5:10] <= .05 + 1e-12)), round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n") }
# comparison with the stored results
for (f in list.files("results_new", "__.*csv$", full.names = TRUE)) { n <- read.csv(f); o <- read.csv(sprintf("results/replications_%s.csv", n$family[1])); o <- o[o$configuration == n$configuration[1], ]
  d <- max(abs(as.matrix(n[5:11]) - as.matrix(o[5:11]))); if (d > 1e-10) cat("differs from the stored result:", basename(f), "largest difference", signif(d, 3), "\n") }
