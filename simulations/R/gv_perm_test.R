# User-level function: permutation test for equality of generalized variances with count-adjusted MCD (A-MCD).
# X: numeric matrix; group: factor; B: permutations; gamma: MCD coverage; delta: family-wise level of the cutoff
# that is used only to COUNT distant rows (no row is removed); Bcut: draws for the cutoff;
# companion = TRUE adds the exact Gaussian Monte Carlo test and simultaneous pairwise intervals.
suppressMessages(library(robustbase))
gv_perm_test <- function(X, group, B = 1999, gamma = 0.75, delta = 0.01, level = 0.05, Bcut = 1999, nsamp = 500,
                         companion = FALSE, seed = NULL, cores = 1L) {
  X <- as.matrix(X); group <- droplevels(factor(group)); stopifnot(all(is.finite(X)), nlevels(group) >= 2)
  if (!is.null(seed)) set.seed(seed)
  p <- ncol(X); G <- split(seq_len(nrow(X)), group); k <- length(G); n <- lengths(G); N <- sum(n); qw <- qchisq(.975, p)
  if (any(n < 2 * p + 1)) stop("each group needs at least 2p + 1 rows")
  bet <- function(g) if (g >= 1) 1 else pchisq(qchisq(g, p), p + 2) / g
  sub <- function(m) as.integer(h.alpha.n(gamma, m, p))
  # consistency and small-sample factors when m0 of the m rows are treated as regular
  fac <- function(m, m0) { h <- sub(m); a <- if (m0 == m) gamma else { u <- (m0 + p + 1L) %/% 2L; if (m0 <= u) 1 else min(1, max(.5, (h - 2 * u + m0) / (2 * (m0 - u)))) }
    c(robustbase:::.MCDcnp2(p, m0, a) / bet(h / m0), robustbase:::.MCDcnp2.rew(p, m0, a) * .975 / pchisq(qw, p + 2)) }
  dist <- function(x, m, R) colSums(backsolve(R, t(x) - m, transpose = TRUE)^2)
  fit <- function(x, cut, what = "tau") { m <- nrow(x); h <- sub(m); na <- if (what == "all") NULL else NA_real_
    f <- tryCatch(suppressWarnings(covMcd(x, alpha = gamma, nsamp = nsamp, names = FALSE)), error = function(e) NULL)
    if (is.null(f) || !is.null(f$singularity)) return(na); s <- x[sort(f$best), , drop = FALSE]
    R0 <- tryCatch(chol(cov(s)), error = function(e) NULL); if (is.null(R0)) return(na); d0 <- dist(x, colMeans(s), R0)
    rew <- function(m0) { cf <- fac(m, m0); y <- x[d0 / cf[1] <= qw, , drop = FALSE]; S <- cov(y) * cf[2]
      R <- tryCatch(chol(S), error = function(e) NULL); if (is.null(R)) NULL else list(center = colMeans(y), cov = S, R = R, tau = 2 * sum(log(diag(R))) / p) }
    a <- rew(m); if (is.null(a)) return(na); d2 <- dist(x, a$center, a$R); if (what == "max") return(max(d2))
    cnt <- min(m - h, sum(d2 > cut)); if (cnt > 0) a <- rew(m - cnt); if (is.null(a)) return(na)
    if (what == "tau") a$tau else c(a, list(count = cnt, distant = which(d2 > cut))) }
  stat <- function(tau) { tau <- matrix(tau, ncol = k); d <- tau - tau[, 1]; as.numeric(p * (N * log((exp(d) %*% n) / N) - d %*% n)) }
  # one seed per task: results do not depend on the number of cores
  sds <- matrix(sample.int(.Machine$integer.max, (2 * k + 2) * max(B, Bcut)), ncol = 2 * k + 2)
  par <- function(R, sl, f) { old <- get(".Random.seed", globalenv()); on.exit(assign(".Random.seed", old, globalenv()))
    parallel::mclapply(seq_len(R), function(b) { set.seed(sds[b, sl]); f() }, mc.cores = cores) }
  un <- unique(n); cu <- vapply(seq_along(un), function(j) { d <- sort(unlist(par(Bcut, j, function() fit(matrix(rnorm(un[j] * p), un[j]), Inf, "max"))), na.last = TRUE); d[is.na(d)] <- Inf
    r <- ceiling((1 - delta / k) * (Bcut + 1)); if (r > Bcut) Inf else d[r] }, 0); cut <- cu[match(n, un)]
  set.seed(sds[1, 2 * k + 2]); F <- lapply(seq_len(k), function(i) fit(X[G[[i]], , drop = FALSE], cut[i], "all"))
  if (any(vapply(F, is.null, TRUE))) { warning("MCD fit to the data failed; p-value set to 1", call. = FALSE); return(list(statistic = NA_real_, p.value = 1, B = B)) }
  tau <- vapply(F, `[[`, 0, "tau"); To <- stat(tau)
  Y <- do.call(rbind, lapply(seq_len(k), function(i) { e <- eigen(F[[i]]$cov / exp(F[[i]]$tau), symmetric = TRUE)
    sweep(X[G[[i]], , drop = FALSE], 2, F[[i]]$center) %*% e$vectors %*% (t(e$vectors) / sqrt(e$values)) })); lab <- rep(seq_len(k), n)
  Tr <- unlist(par(B, 2 * k + 1, function() { l <- lab[sample.int(N)]; t <- vapply(seq_len(k), function(i) fit(Y[l == i, , drop = FALSE], cut[i]), 0); if (anyNA(t)) NA_real_ else stat(t) }))
  failed <- sum(is.na(Tr)); Tr[is.na(Tr)] <- Inf
  out <- list(statistic = To, p.value = (1 + sum(Tr >= To)) / (B + 1), B = B, failed = failed, n = n, cutoff = setNames(cut, names(G)),
    count = setNames(vapply(F, function(f) f$count, 0), names(G)), distant = setNames(lapply(seq_len(k), function(i) G[[i]][F[[i]]$distant]), names(G)), log_gv = setNames(p * tau, names(G)))
  if (companion) { ref <- vapply(seq_len(k), function(i) unlist(par(B, k + i, function() fit(matrix(rnorm(n[i] * p), n[i]), cut[i]))), numeric(B))
    Tg <- stat(ref); Tg[is.na(Tg)] <- Inf; out$p.companion <- (1 + sum(Tg >= To)) / (B + 1)
    pr <- t(combn(k, 2)); s <- sqrt(1 / n[pr[, 1]] + 1 / n[pr[, 2]]); M <- apply(abs(p * (ref[, pr[, 1], drop = FALSE] - ref[, pr[, 2], drop = FALSE])) / rep(s, each = B), 1, max); M[is.na(M)] <- Inf
    est <- p * (tau[pr[, 1]] - tau[pr[, 2]]); r <- ceiling((1 - level) * (B + 1)); q <- if (r > B) Inf else sort(M)[r]
    out$pairs <- data.frame(pair = paste(names(G)[pr[, 1]], names(G)[pr[, 2]], sep = "/"), log_ratio = est, lower = est - q * s, upper = est + q * s,
      p.adj = vapply(abs(est) / s, function(z) (1 + sum(M >= z)) / (B + 1), 0), row.names = NULL) }
  out
}
