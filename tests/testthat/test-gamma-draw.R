# 0.4.10: the moderator sampler draws gamma with the unit coefficients integrated out (control$gamma_draw = "marginal"),
# then the unit coefficients given gamma. The scheme up to 0.4.9 ("conditional") has the same posterior but hardly moves
# the level of the unit effects when tau is small next to the sampling error of a unit's effect.

gd_panel <- function(n_tr = 30, n_dn = 40, Tn = 50, het = 0, noise = 1, seed = 5) {
  set.seed(seed)
  ids <- seq_len(n_tr + n_dn); tt <- c(sample(25:35, n_tr, TRUE), rep(NA, n_dn))
  d <- data.table::CJ(customer_id = ids, wID = seq_len(Tn))
  grp <- rep(c(0, 1), length.out = length(ids)); z1 <- stats::rnorm(length(ids)) + 1.2 * grp; u <- stats::rnorm(length(ids), 0, het)
  d[, `:=`(grp = grp[customer_id], z1 = z1[customer_id], tt = tt[customer_id])]
  d[, budgetdummy := as.integer(!is.na(tt) & wID >= tt)]
  d[, y := 10 + stats::rnorm(length(ids))[customer_id] + noise * stats::rnorm(.N) + (-0.5 + 0.4 * grp + 0.2 * z1 + u[customer_id]) * budgetdummy]
  d[, tt := NULL]
  tr <- as.character(ids[seq_len(n_tr)]); dn <- as.character(ids[-seq_len(n_tr)])
  W <- matrix(0, length(ids), n_tr, dimnames = list(as.character(ids), tr))
  for (j in seq_len(n_tr)) { w <- stats::runif(n_dn); W[dn, j] <- w / sum(w) }
  list(d = d, W = W)
}
gd_prep <- function(p, fz = budgetdummy ~ grp + z1) prepare_data_general(dta = p$d, W = p$W, y_name = "y", f.X = y ~ 1 + budgetdummy, f.Z = fz,
  id_col = "customer_id", time_col = "wID", tr_col = "budgetdummy", treat_type = "binary", second_stage = "moderators", first_stage = "none", verbose = FALSE)
# gap series, one per treated unit, each unit its own pseudo-panel (as budgetsc's gap backend prepares the data)
gd_gaps <- function(n_tr = 40, Tn = 50, effect = 0, het = 0, noise = 300, seed = 4) {
  set.seed(seed); ids <- seq_len(n_tr); tt <- sample(25:30, n_tr, TRUE); u <- stats::rnorm(n_tr, 0, het)
  d <- data.table::CJ(customer_id = ids, wID = seq_len(Tn)); d[, budgetdummy := as.integer(wID >= tt[customer_id])]
  d[, y := noise * stats::rnorm(.N) + (effect + u[customer_id]) * budgetdummy]
  W <- diag(n_tr); dimnames(W) <- list(as.character(ids), as.character(ids))
  list(d = d, W = W)
}
gd_run <- function(g, seed, n_iter = 1200, burn_in = 200, ...) { set.seed(seed); out <- NULL
  utils::capture.output(out <- gibbs_postscm(g, n_iter = n_iter, burn_in = burn_in, control = list(Sigma_gamma_prior = 1000, a_sigma_tau_prior = 5, b_sigma_tau_prior = 1, ...))); out }
gd_effect <- function(g, post) { K <- length(g$cov$Xcols); J <- g$cov$J0; rowMeans(post$beta_samples[, (seq_len(J) - 1L) * K + g$cov$intX, drop = FALSE]) }
acf1 <- function(x) stats::acf(x, lag.max = 1, plot = FALSE)$acf[2]

test_that("the marginal distribution of gamma is the one of the joint posterior of gamma and the unit coefficients", {
  set.seed(11); J <- 7; K <- 3; G <- 3; k <- 2
  X_list <- lapply(seq_len(J), function(j) cbind(1, stats::rbinom(30, 1, 0.5), stats::rnorm(30)))
  w_list <- lapply(seq_len(J), function(j) stats::runif(30, 0.2, 1.5)); y_list <- lapply(seq_len(J), function(j) stats::rnorm(30, 2))
  Z <- cbind(1, stats::rbinom(J, 1, 0.5), stats::rnorm(J)); tau <- c(0.7, 0.4, 1.3); sigma2 <- 1.7; S0inv <- diag(1 / 50, G); mu0 <- c(0.3, -0.2, 0.1)
  pre <- scmBayesPost:::.precompute_unit_stats(X_list, w_list, y_list, K, J)
  ms <- scmBayesPost:::.unit_marginal_stats(pre$XtWX, pre$XtWy, tau, sigma2, K, J, k)
  V <- solve(crossprod(Z * ms$c, Z) + S0inv); m <- V %*% (crossprod(Z, ms$d) + S0inv %*% mu0)
  ## brute force: the joint precision of (gamma, beta_1, ..., beta_J) given tau and sigma2
  n <- G + J * K; P <- matrix(0, n, n); b <- numeric(n); Dinv <- diag(1 / tau^2)
  P[1:G, 1:G] <- S0inv; b[1:G] <- S0inv %*% mu0
  for (j in seq_len(J)) { ix <- G + (j - 1) * K + seq_len(K); E <- matrix(0, K, G); E[k, ] <- Z[j, ]        # prior mean of beta_j is E gamma
    P[ix, ix] <- pre$XtWX[[j]] / sigma2 + Dinv; b[ix] <- pre$XtWy[[j]] / sigma2
    P[1:G, 1:G] <- P[1:G, 1:G] + t(E) %*% Dinv %*% E; P[ix, 1:G] <- -Dinv %*% E; P[1:G, ix] <- -t(E) %*% Dinv }
  Sig <- solve(P)
  expect_equal(V, Sig[1:G, 1:G], tolerance = 1e-8, ignore_attr = TRUE); expect_equal(as.numeric(m), as.numeric(Sig %*% b)[1:G], tolerance = 1e-8)
  ## one coefficient per unit: the precision with which a unit informs the second level is 1 / (sampling variance + tau^2)
  p1 <- scmBayesPost:::.precompute_unit_stats(lapply(X_list, function(x) x[, 2, drop = FALSE]), w_list, y_list, 1L, J)
  m1 <- scmBayesPost:::.unit_marginal_stats(p1$XtWX, p1$XtWy, 0.4, sigma2, 1L, J, 1L); v <- sigma2 / unlist(p1$XtWX)
  expect_equal(m1$c, 1 / (v + 0.4^2), tolerance = 1e-10); expect_equal(m1$d, (unlist(p1$XtWy) / unlist(p1$XtWX)) / (v + 0.4^2), tolerance = 1e-10)
})

test_that("control$gamma_draw is checked, and \"marginal\" is the default", {
  expect_identical(resolve_sampler_control()$gamma_draw, "marginal"); expect_identical(resolve_sampler_control(list(gamma_draw = "conditional"))$gamma_draw, "conditional")
  expect_error(resolve_sampler_control(list(gamma_draw = "joint")), "marginal")
  expect_error(resolve_sampler_control(list(gama_draw = "marginal")), "Unknown control parameter")
})

test_that("the sampler draws gamma from its stated marginal distribution", {
  skip_on_cran()
  p <- gd_panel(het = 0.3); g <- gd_prep(p); post <- gd_run(g, 7, n_iter = 1700, burn_in = 200)
  Z <- g$Z_block; G <- ncol(Z); K <- length(g$cov$Xcols); J <- g$cov$J0; k <- g$cov$intX; S <- nrow(post$gamma_samples)
  pre <- scmBayesPost:::.precompute_unit_stats(g$X_list, g$w_list, g$y_list, K, J)
  ## gamma of draw s was drawn given tau and sigma2 of draw s - 1
  e <- t(vapply(2:S, function(s) {
    ms <- scmBayesPost:::.unit_marginal_stats(pre$XtWX, pre$XtWy, post$tau_samples[s - 1, ], post$sigma2_samples[s - 1], K, J, k)
    V <- solve(crossprod(Z * ms$c, Z) + diag(1 / 1000, G)); m <- V %*% crossprod(Z, ms$d)
    as.numeric(backsolve(chol(V), post$gamma_samples[s, ] - m, transpose = TRUE)) }, numeric(G)))
  expect_lt(max(abs(stats::cov(e) - diag(G))), 0.15); expect_lt(max(abs(colMeans(e))), 0.1)
})

test_that("both schemes give the same posterior where both mix", {
  skip_on_cran()
  p <- gd_panel(n_tr = 40, het = 0.6, noise = 0.6, seed = 3); g <- gd_prep(p)          # the effects differ across units by much more than their sampling error
  a <- gd_run(g, 1, n_iter = 4200, burn_in = 200); b <- gd_run(g, 2, n_iter = 4200, burn_in = 200, gamma_draw = "conditional")
  ea <- gd_effect(g, a); eb <- gd_effect(g, b); k <- g$cov$intX
  expect_lt(abs(acf1(eb)), 0.6)                                                         # the conditional scheme mixes here
  expect_lt(abs(mean(ea) - mean(eb)), 0.25 * stats::sd(ea)); expect_equal(stats::sd(ea), stats::sd(eb), tolerance = 0.15)
  sg <- apply(a$gamma_samples, 2, stats::sd)
  expect_true(all(abs(colMeans(a$gamma_samples) - colMeans(b$gamma_samples)) < 0.3 * sg)); expect_equal(sg, apply(b$gamma_samples, 2, stats::sd), tolerance = 0.15)
  expect_equal(mean(a$tau_samples[, k]), mean(b$tau_samples[, k]), tolerance = 0.1); expect_equal(mean(a$sigma2_samples), mean(b$sigma2_samples), tolerance = 0.05)
})

test_that("where tau is small the marginal scheme mixes and seeds agree; the conditional scheme does not", {
  skip_on_cran()
  ## no heterogeneity and an outcome on a large scale: the sampling error of a unit's effect (about 85) is far above the spread
  ## the prior of tau allows (inverse gamma(5, 1) on tau^2, so tau near 0.5), and tau settles there
  p <- gd_gaps(); g <- gd_prep(p, fz = budgetdummy ~ 1); k <- g$cov$intX
  pm <- lapply(1:3, function(s) gd_run(g, s)); pc <- lapply(1:3, function(s) gd_run(g, s, gamma_draw = "conditional"))
  m <- lapply(pm, function(x) gd_effect(g, x)); cnd <- lapply(pc, function(x) gd_effect(g, x))
  expect_lt(max(vapply(c(pm, pc), function(x) stats::median(x$tau_samples[, k]), 0)), 2)          # tau is small in both
  expect_lt(max(abs(vapply(m, acf1, 0))), 0.3); expect_gt(min(vapply(cnd, acf1, 0)), 0.9)
  ## marginal: the three seeds give the same answer to within Monte Carlo error, and the spread of a chain is the posterior's.
  ## With tau near 0 for both coefficients the units share one effect and have no intercepts of their own, so the effect is the
  ## mean of the post rows: precision (number of post rows) / sigma2, plus that of its prior, 1 / 1000
  mm <- vapply(m, mean, 0); sm <- vapply(m, stats::sd, 0)
  expect_lt(diff(range(mm)), 0.3 * mean(sm)); expect_lt(max(sm) / min(sm), 1.2)
  expect_equal(mean(sm), 1 / sqrt(sum(p$d$budgetdummy) / mean(pm[[1]]$sigma2_samples) + 1 / 1000), tolerance = 0.1)
  ## conditional: each chain covers a sliver of that posterior, somewhere inside it
  expect_lt(max(vapply(cnd, stats::sd, 0)), 0.5 * mean(sm)); expect_true(all(abs(vapply(cnd, mean, 0) - mean(mm)) < 4 * mean(sm)))
})
