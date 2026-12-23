# Writes the simulated observations of chosen replications as CSV files (folder raw_data).
# All raw data sets of the paper together would need about 3.6 GB, so they are regenerated from their seeds when needed.
# Terminal: Rscript 6_make_data.R contam pos_e0.2_M10 1-5     family, configuration, replications (see results/configurations.csv)
# RStudio:  source("R/study.R"); then use make_data("contam", "pos_e0.2_M10", 1:5) after sourcing this file
source("R/study.R")
make_data <- function(family, configuration, reps) { z <- all_configs()[[paste(family, configuration, sep = "/")]]; if (is.null(z)) stop("unknown configuration; see results/configurations.csv")
  reps <- reps[reps <= z$R]; dir.create("raw_data", FALSE); d <- do.call(rbind, lapply(reps, function(r) { set.seed(z$seed0 + r); X <- z$generate(); do.call(rbind, lapply(seq_along(X), function(i) data.frame(replication = r, group = i, row = seq_len(nrow(X[[i]])), X[[i]]))) }))
  f <- sprintf("raw_data/%s__%s__%d-%d.csv", family, configuration, min(reps), max(reps)); write.csv(d, f, row.names = FALSE); cat(f, nrow(d), "rows,", round(file.size(f)/1e6, 2), "MB\n"); invisible(d) }
a <- commandArgs(TRUE); if (length(a) == 3) { r <- as.integer(strsplit(a[3], "-")[[1]]); make_data(a[1], a[2], r[1]:r[length(r)]) }
