# Compares a new run of 17_full.R with the stored results, replication by replication.
# Usage: Rscript 28_check_reproduction.R <folder of the new run, relative to GVW>
# The new run may contain only the first replications of each cell (GVR).
W <- Sys.getenv("GVW")
new_dir <- file.path(W, commandArgs(TRUE)[1])
old_dir <- file.path(W, "results/full")
new_files <- list.files(new_dir, "\\.rds$")
common <- intersect(new_files, list.files(old_dir, "\\.rds$"))
pcol <- c("LRT", "BMLRT", "FMCD", "AMCD", "MCF", "MCA")

res <- do.call(rbind, lapply(common, function(f) {
  new <- readRDS(file.path(new_dir, f))
  old <- readRDS(file.path(old_dir, f))
  old <- old[match(new$rep, old$rep), ]
  do.call(rbind, lapply(c(pcol, "mhat"), function(m) {
    d <- abs(new[[m]] - old[[m]])
    data.frame(family = sub("_.*", "", f), cell = f, column = m,
               n = length(d), equal = sum(d <= 1e-8), largest = max(d),
               decision = if (m == "mhat") NA else
                 sum((new[[m]] <= 0.05) != (old[[m]] <= 0.05)))
  }))
}))
cat(R.version.string, "| robustbase", as.character(packageVersion("robustbase")),
    "|", R.version$platform, "\n")
cat("cells compared:", length(common), " new cells without stored results:",
    length(new_files) - length(common), "\n\n")
tab <- function(by) {
  s <- aggregate(cbind(n, equal) ~ ., res[c(by, "n", "equal")], sum)
  s$largest <- aggregate(res$largest, res[by], max)$x
  s$decisions.changed <- aggregate(res$decision, res[by], sum, na.rm = TRUE)$x
  s
}
cat("Values equal up to 1e-8, by column\n"); print(tab("column"), row.names = FALSE)
cat("\nBy family\n"); print(tab("family"), row.names = FALSE)
bad <- res[res$equal < res$n, ]
if (nrow(bad)) { cat("\nCells with differences\n"); print(bad, row.names = FALSE) }
