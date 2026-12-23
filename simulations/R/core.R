# Core functions: exact Monte Carlo calibration of MCD generalized-variance tests.
suppressMessages({library(robustbase); library(parallel)})
GAMMA0 <- 0.75; DELTA_DET <- 0.01   # MCD coverage; family-wise false-flag level of the screen
mcd_fit2 <- function(X, gamma = GAMMA0) {
  # covMcd returns the same location/scatter as rrcov::CovMcd (checked: 01_checks.R)
  f <- tryCatch(suppressWarnings(covMcd(X, alpha = gamma, names = FALSE)), error = function(e) NULL)
  bad <- list(ok = FALSE, tau = NA_real_)
  if (is.null(f) || any(!is.finite(f$cov))) return(bad)
  R <- tryCatch(chol(f$cov), error = function(e) NULL)
  if (is.null(R)) return(bad)
  d2 <- colSums(backsolve(R, t(X) - f$center, transpose = TRUE)^2)
  list(ok = TRUE, tau = 2 * sum(log(diag(R))) / ncol(X), d2 = d2)
}
tau_class <- function(X) { S <- crossprod(sweep(X, 2, colMeans(X))) / nrow(X)
  as.numeric(determinant(S)$modulus) / ncol(X) }
# T for a matrix of log determinant-root scales (rows = datasets)
gv_T <- function(tau, n_i, p) { tau <- matrix(tau, ncol = length(n_i)); n <- sum(n_i)
  m <- tau - tau[, 1]
  as.numeric(p * (n * log((exp(m) %*% n_i) / n) - m %*% n_i)) }
rlaw <- function(n, p, nu) { Z <- matrix(rnorm(n * p), n); if (is.finite(nu)) Z <- Z / sqrt(rchisq(n, nu) / nu); Z }
# Exact p-value with the conservative failure convention of Theorem 1
mc_p <- function(Tobs, Tref) { Tref <- ifelse(is.finite(Tref), Tref, Inf)
  if (!is.finite(Tobs)) return(1); (1 + sum(Tref >= Tobs)) / (length(Tref) + 1) }

# ---- cached null draws of (tau, max d2) for one group; block g = group slot ----
NC <- as.integer(Sys.getenv("GVNC","6")); NCH <- 28L; NDRAW <- 8000L; KMAX <- 5L
cache_dir <- file.path(Sys.getenv("GVW", "."), "cache"); dir.create(cache_dir, FALSE, TRUE)
null_tab <- function(n, p, gamma = GAMMA0, nu = Inf, ndraw = NDRAW, kmax = 2L) {
  # ndraw x kmax matrix of independent draws, plus the pooled max-distance sample
  f <- file.path(cache_dir, sprintf("tab_n%d_p%d_g%.2f_nu%s_B%d_k%d.rds", n, p, gamma, format(nu), ndraw, kmax))
  if (file.exists(f)) return(readRDS(f))
  N <- ndraw * kmax; ch <- split(seq_len(N), cut(seq_len(N), NCH, labels = FALSE))
  base <- 7000000L + 1000L * n + 37L * p + round(100 * gamma) * 11L + if (is.finite(nu)) round(nu * 10) * 100003L else 0L
  r <- mclapply(seq_along(ch), function(j) { set.seed(base + 1000003L * (j %% 200L))
    t(vapply(ch[[j]], function(i) { a <- mcd_fit2(rlaw(n, p, nu), gamma); if (a$ok) c(a$tau, max(a$d2)) else c(NA, NA) }, numeric(2))) },
    mc.cores = NC, mc.preschedule = FALSE)
  r <- do.call(rbind, r); out <- list(tau = matrix(r[, 1], ndraw, kmax), dmax = r[, 2], fail = sum(is.na(r[, 1])))
  saveRDS(out, f); out }
cls_tab <- function(n, p, ndraw = NDRAW, kmax = 2L) { # log|S|/p via Bartlett decomposition
  f <- file.path(cache_dir, sprintf("cls_n%d_p%d_B%d_k%d.rds", n, p, ndraw, kmax)); if (file.exists(f)) return(readRDS(f))
  set.seed(9000000L + 100L * n + p); N <- ndraw * kmax
  x <- rowSums(vapply(seq_len(p), function(j) log(rchisq(N, n - j)), numeric(N))) / p - log(n)
  x <- matrix(x, ndraw, kmax); saveRDS(x, f); x }
wilson <- function(r, n, z = qnorm(.975)) { ph <- r / n; c0 <- (ph + z^2 / (2 * n)) / (1 + z^2 / n)
  h <- z * sqrt(ph * (1 - ph) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); cbind(lo = c0 - h, hi = c0 + h) }

# All new analytic/MC procedures on one dataset. `cut` = list of cutoffs; `ref` = function(n_vec, type) -> null T draws
cutoff <- function(n, p, gamma, k, kmax) quantile(null_tab(n, p, gamma, kmax = kmax)$dmax, 1 - DELTA_DET / k, na.rm = TRUE, names = FALSE)
.refenv <- new.env()
ref_T <- function(n_i, p, gamma, type, kmax) { key <- paste(type, p, gamma, kmax, paste(n_i, collapse = "_"))
  if (!is.null(.refenv[[key]])) return(.refenv[[key]])
  tau <- vapply(seq_along(n_i), function(i) if (type == "mcd") null_tab(n_i[i], p, gamma, kmax = kmax)$tau[, i] else cls_tab(n_i[i], p, kmax = kmax)[, i], numeric(NDRAW))
  v <- gv_T(tau, n_i, p); .refenv[[key]] <- v; v }
stage1 <- function(X, gamma, cuts) { # observed statistics needed by all methods
  p <- ncol(X[[1]]); k <- length(X); n_i <- vapply(X, nrow, 1L)
  f <- lapply(X, mcd_fit2, gamma = gamma); ok <- all(vapply(f, `[[`, TRUE, "ok"))
  keep <- lapply(seq_len(k), function(i) if (f[[i]]$ok) f[[i]]$d2 <= cuts[i] else rep(TRUE, n_i[i]))
  mdel <- vapply(keep, function(z) sum(!z), 1L)
  X2 <- lapply(seq_len(k), function(i) if (mdel[i]) X[[i]][keep[[i]], , drop = FALSE] else X[[i]])
  tau2 <- vapply(seq_len(k), function(i) if (mdel[i]) mcd_fit2(X2[[i]], gamma)$tau else f[[i]]$tau, 0)
  list(tau = vapply(f, `[[`, 0, "tau"), tauc = vapply(X, tau_class, 0), n = n_i, n2 = n_i - mdel,
       tau2 = tau2, tau2c = vapply(X2, tau_class, 0), keep = keep) }
