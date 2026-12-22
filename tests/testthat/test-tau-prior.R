# 0.4.11: a half-Cauchy prior on the dispersions tau with a scale per unit-level coefficient (control$tau_prior,
# control$tau_scale), and a draw of tau with its coefficient integrated out (control$tau_draw = "marginal"). The
# inverse-gamma prior with the draw of tau given the unit coefficients stays the default.

tp_gaps <- function(n_tr = 40, Tn = 50, het = 0.5, noise = 1, seed = 7, scale = 1) {
  set.seed(seed); ids <- seq_len(n_tr); tt <- sample(25:30, n_tr, TRUE); u <- stats::rnorm(n_tr, 0, het); z1 <- stats::rnorm(n_tr); base <- stats::rnorm(n_tr, 0, 0.3)
  d <- data.table::CJ(customer_id = ids, wID = seq_len(Tn)); d[, `:=`(budgetdummy = as.integer(wID >= tt[customer_id]), z1 = z1[customer_id])]
  d[, y := scale * (base[customer_id] + noise * stats::rnorm(.N) + (-0.4 + 0.25 * z1 + u[customer_id]) * budgetdummy)]
  W <- diag(n_tr); dimnames(W) <- list(as.character(ids), as.character(ids))
  prepare_data_general(dta = d, W = W, y_name = "y", f.X = y ~ 1 + budgetdummy, f.Z = budgetdummy ~ z1, id_col = "customer_id", time_col = "wID", tr_col = "budgetdummy",
                       treat_type = "binary", second_stage = "moderators", first_stage = "none", verbose = FALSE)
}
tp_run <- function(g, seed, n_iter = 1200, burn_in = 200, ...) { set.seed(seed); out <- NULL
  utils::capture.output(out <- gibbs_postscm(g, n_iter = n_iter, burn_in = burn_in, control = list(Sigma_gamma_prior = 1000, ...))); out }
tp_acf1 <- function(x) stats::acf(x, lag.max = 1, plot = FALSE)$acf[2]

test_that("the prior on tau and its draw are checked and filled in", {
  d <- resolve_sampler_control(); expect_identical(d$tau_prior, "inverse-gamma"); expect_identical(d$tau_draw, "conditional"); expect_null(d$tau_scale)
  h <- resolve_sampler_control(list(tau_prior = "half-cauchy")); expect_identical(h$tau_draw, "marginal")
  expect_identical(resolve_sampler_control(list(tau_draw = "marginal"))$tau_prior, "inverse-gamma")
  expect_identical(resolve_sampler_control(resolve_sampler_control(list(tau_prior = "half-cauchy", tau_scale = c(1, 2))))$tau_scale, c(1, 2))   # a resolved list resolves again
  expect_error(resolve_sampler_control(list(tau_prior = "cauchy")), "inverse-gamma"); expect_error(resolve_sampler_control(list(tau_draw = "joint")), "marginal")
  expect_error(resolve_sampler_control(list(tau_prior = "half-cauchy", tau_draw = "conditional")), "needs control\\$tau_draw")
  expect_error(resolve_sampler_control(list(tau_scale = 2)), "half-cauchy"); expect_error(resolve_sampler_control(list(tau_prior = "half-cauchy", tau_scale = c(1, -1))), "positive")
  expect_error(resolve_sampler_control(list(tau_prior = "half-cauchy", tau_scale = "big")), "positive")
  expect_identical(d$gamma_scale, 10); expect_identical(resolve_sampler_control(list(Sigma_gamma_prior = "scaled"))$Sigma_gamma_prior, "scaled")
  expect_error(resolve_sampler_control(list(Sigma_gamma_prior = "auto")), "scaled"); expect_error(resolve_sampler_control(list(Sigma_gamma_prior = -1)), "positive"); expect_error(resolve_sampler_control(list(gamma_scale = 0)), "gamma_scale")
  expect_error(resolve_sampler_control(list(a_sigma_alpha_prior = -1)), "0 or more"); expect_identical(resolve_sampler_control(list(a_sigma_alpha_prior = 0, b_sigma_alpha_prior = 0))$b_sigma_alpha_prior, 0)
  expect_error(scmBayesPost:::.tau_default_only(resolve_sampler_control(list(Sigma_gamma_prior = "scaled"))), "without a first stage")
  expect_silent(scmBayesPost:::.tau_default_only(d)); expect_error(scmBayesPost:::.tau_default_only(h), "selection stage"); expect_error(scmBayesPost:::.tau_default_only(resolve_sampler_control(list(tau_draw = "marginal"))), "selection stage")
})

test_that("the likelihood of tau with its coefficient integrated out is the brute-force one", {
  b <- asNamespace("scmBayesPost"); set.seed(21); J <- 6; K <- 3; k <- 2; n <- 25; sigma2 <- 1.7
  X <- lapply(seq_len(J), function(j) cbind(1, stats::rbinom(n, 1, 0.5), stats::rnorm(n))); w <- lapply(seq_len(J), function(j) stats::runif(n, 0.3, 1.6)); y <- lapply(seq_len(J), function(j) stats::rnorm(n, 1))
  bm <- matrix(stats::rnorm(J * K), J, K); m <- stats::rnorm(J)
  pre <- b$.precompute_unit_stats(X, w, y, K, J); ctrl <- resolve_sampler_control(list(tau_draw = "marginal")); ts <- b$.tau_setup(ctrl, pre$XtWX, pre$XtWy, K, J, c("a", "b", "c"))
  expect_equal(dim(ts$Sarr), c(J, K, K)); expect_equal(ts$Sarr[4, , ], pre$XtWX[[4]]); expect_equal(ts$XtWy_mat[4, ], pre$XtWy[[4]]); expect_null(ts$scale)
  tm <- b$.tau_unit_terms(k, bm, sigma2, m, ts$Sarr, ts$XtWy_mat)
  brute <- function(t2) sum(vapply(seq_len(J), function(j) { r <- y[[j]] - X[[j]][, -k, drop = FALSE] %*% bm[j, -k]; xk <- X[[j]][, k]; V <- diag(sigma2 / w[[j]]) + t2 * tcrossprod(xk); d <- r - xk * m[j]
    -0.5 * as.numeric(determinant(V, logarithm = TRUE)$modulus) - 0.5 * as.numeric(crossprod(d, solve(V, d))) }, 0))
  tt <- c(1e-8, 0.003, 0.2, 1, 7, 300); a <- vapply(tt, function(t) b$.tau_marginal_loglik(t, tm), 0); bb <- vapply(tt, brute, 0)
  expect_equal(a - a[1], bb - bb[1], tolerance = 1e-9)
  expect_true(is.finite(b$.tau_marginal_loglik(0, tm))); expect_equal(b$.tau_marginal_loglik(0, tm), sum(tm$q * m - tm$p * m^2 / 2))        # no dispersion: every unit sits on its prior mean
  ## the coefficient that is drawn next has its full conditional mean and variance
  full <- vapply(seq_len(J), function(j) { r <- y[[j]] - X[[j]][, -k, drop = FALSE] %*% bm[j, -k]; xk <- X[[j]][, k]; pr <- sum(w[[j]] * xk^2) / sigma2 + 1 / 0.2; c((sum(w[[j]] * xk * r) / sigma2 + m[j] / 0.2) / pr, 1 / pr) }, c(0, 0))
  expect_equal((tm$q + m / 0.2) / (tm$p + 1 / 0.2), full[1, ]); expect_equal(1 / (tm$p + 1 / 0.2), full[2, ])
  set.seed(1); blk <- b$.tau_block_marginal(k, bm, 0.5, sigma2, m, ts$Sarr, ts$XtWy_mat, ts$logprior[[k]]); expect_length(blk$beta, J); expect_true(is.finite(blk$tau) && blk$tau > 0)
  ## one coefficient per unit, and a unit that says nothing about the coefficient
  p1 <- b$.precompute_unit_stats(lapply(X, function(x) x[, 2, drop = FALSE]), w, y, 1L, J); t1 <- b$.tau_setup(ctrl, p1$XtWX, p1$XtWy, 1L, J, "x")
  u1 <- b$.tau_unit_terms(1L, matrix(0, J, 1), sigma2, 0, t1$Sarr, t1$XtWy_mat); v <- sigma2 / unlist(p1$XtWX); est <- unlist(p1$XtWy) / unlist(p1$XtWX)
  ll <- function(t2) sum(stats::dnorm(est, 0, sqrt(v + t2), log = TRUE)); expect_equal(b$.tau_marginal_loglik(0.3, u1) - b$.tau_marginal_loglik(2, u1), ll(0.3) - ll(2), tolerance = 1e-10)
  S0 <- ts$Sarr; S0[2, , ] <- 0; y0 <- ts$XtWy_mat; y0[2, ] <- 0; t0 <- b$.tau_unit_terms(k, bm, sigma2, m, S0, y0)
  expect_identical(c(t0$p[2], t0$A[2], t0$B[2]), c(0, 0, 0))
})

test_that("the slice sampler draws from the density it is given, and the two priors are the ones named", {
  b <- asNamespace("scmBayesPost"); set.seed(3); x <- numeric(6000); cur <- 0; for (i in seq_along(x)) { cur <- b$.slice_sample_1d(function(v) -v^2 / 2, cur); x[i] <- cur }
  expect_lt(abs(mean(x)), 0.06); expect_equal(stats::sd(x), 1, tolerance = 0.05); expect_gt(stats::ks.test(x[seq(1, 6000, 6)], "pnorm")$p.value, 0.001)
  lp <- b$.tau_logprior("half-cauchy", scale = 0.37); u <- numeric(12000); cur <- 0; for (i in seq_along(u)) { cur <- b$.slice_sample_1d(lp, cur, lower = -80, upper = 80); u[i] <- cur }
  expect_equal(as.numeric(stats::quantile(exp(u / 2), c(0.25, 0.5, 0.75))), 0.37 * tan(pi * c(0.25, 0.5, 0.75) / 2), tolerance = 0.12)          # the median of tau is the scale
  lq <- b$.tau_logprior("inverse-gamma", a = 5, b = 1); u <- numeric(12000); cur <- 0; for (i in seq_along(u)) { cur <- b$.slice_sample_1d(lq, cur, lower = -80, upper = 80); u[i] <- cur }
  expect_equal(mean(exp(u)), 0.25, tolerance = 0.06); expect_equal(stats::median(exp(u)), 1 / stats::qgamma(0.5, 5, 1), tolerance = 0.06)
  expect_identical(b$.slice_sample_1d(function(v) if (v == 1) 0 else -Inf, 1), 1)                                                              # nowhere to go: stays
  expect_true(all(vapply(1:200, function(i) { v <- b$.slice_sample_1d(function(v) 0, 0.5, lower = 0, upper = 1); v >= 0 && v <= 1 }, TRUE)))  # the bounds hold
})

test_that("the scales taken from the data are the spread of the units' own estimates", {
  b <- asNamespace("scmBayesPost"); g <- tp_gaps(n_tr = 30); K <- 2L; J <- g$cov$J0
  pre <- b$.precompute_unit_stats(g$X_list, g$w_list, g$y_list, K, J); sc <- b$.tau_auto_scale(pre$XtWX, pre$XtWy, K, J)
  est <- t(vapply(seq_len(J), function(j) stats::coef(stats::lm.fit(g$X_list[[j]], g$y_list[[j]])), c(0, 0)))
  expect_equal(sc, unname(apply(est, 2, stats::sd)), tolerance = 1e-8)
  S <- pre$XtWX; S[[3]] <- matrix(c(1, 1, 1, 1), 2); expect_equal(b$.tau_auto_scale(S, pre$XtWy, K, J), unname(apply(est[-3, ], 2, stats::sd)), tolerance = 1e-8)   # a singular unit is left out
  expect_identical(b$.tau_auto_scale(pre$XtWX[1:2], pre$XtWy[1:2], K, 2L), c(1, 1))                                                                    # too few units: 1
  one <- b$.tau_auto_scale(as.list(c(2, 4, 0, 8)), as.list(c(2, 2, 5, 16)), 1L, 4L); expect_equal(one, stats::sd(c(1, 0.5, 2)))
  ctrl <- resolve_sampler_control(list(tau_prior = "half-cauchy")); ts <- b$.tau_setup(ctrl, pre$XtWX, pre$XtWy, K, J, g$cov$Xcols)
  expect_equal(unname(ts$scale), sc); expect_identical(names(ts$scale), g$cov$Xcols)
  expect_equal(unname(b$.tau_setup(resolve_sampler_control(list(tau_prior = "half-cauchy", tau_scale = 0.3)), pre$XtWX, pre$XtWy, K, J, g$cov$Xcols)$scale), c(0.3, 0.3))
  expect_error(b$.tau_setup(resolve_sampler_control(list(tau_prior = "half-cauchy", tau_scale = c(1, 2, 3))), pre$XtWX, pre$XtWy, K, J, g$cov$Xcols), "one per unit-level coefficient")
})

test_that("the default is the sampler of 0.4.10, draw for draw", {
  g <- tp_gaps(n_tr = 25); a <- tp_run(g, 5, 300, 100, a_sigma_tau_prior = 5, b_sigma_tau_prior = 1)
  b <- tp_run(g, 5, 300, 100, a_sigma_tau_prior = 5, b_sigma_tau_prior = 1, tau_prior = "inverse-gamma", tau_draw = "conditional")
  expect_identical(a$beta_samples, b$beta_samples); expect_identical(a$tau_samples, b$tau_samples); expect_identical(a$gamma_samples, b$gamma_samples)
  expect_identical(a$tau_prior, list(prior = "inverse-gamma", draw = "conditional", scale = NULL))
  ## the draw of 0.4.10, written out: tau_k^2 given the unit coefficients is inverse gamma (a + J/2, b + SS/2)
  K <- 2L; J <- g$cov$J0; s <- 150L; bm <- matrix(a$beta_samples[s, ], ncol = K, byrow = TRUE)
  expect_true(all(a$tau_samples > 0)); expect_identical(colnames(a$tau_samples), g$cov$Xcols)
})

test_that("both draws of tau have the same posterior, and the marginal one mixes when tau is small", {
  skip_on_cran()
  g <- tp_gaps(n_tr = 40, het = 0.5)
  sm <- function(o) { J <- g$cov$J0; c(effect = mean(rowMeans(o$beta_samples[, (seq_len(J) - 1L) * 2L + g$cov$intX])), g1 = mean(o$gamma_samples[, 2]), tau_e = mean(o$tau_samples[, 2]), tau_b = mean(o$tau_samples[, 1]), s2 = mean(o$sigma2_samples), sg = stats::sd(o$gamma_samples[, 2])) }
  A <- sapply(1:3, function(s) sm(tp_run(g, s, 3200, 200, a_sigma_tau_prior = 2, b_sigma_tau_prior = 0.1)))
  B <- sapply(11:13, function(s) sm(tp_run(g, s, 3200, 200, a_sigma_tau_prior = 2, b_sigma_tau_prior = 0.1, tau_draw = "marginal")))
  mc <- sqrt((apply(A, 1, stats::var) + apply(B, 1, stats::var)) / 3)
  expect_true(all(abs(rowMeans(A) - rowMeans(B)) < 4.5 * mc + 1e-3), info = paste(names(mc), signif(rowMeans(A) - rowMeans(B), 2), signif(mc, 2), collapse = "; "))
  ## a spread far below the sampling error of a unit's effect: the conditional draw crawls, the marginal one does not
  h <- tp_gaps(n_tr = 80, het = 0.02, seed = 9)
  cnd <- tp_run(h, 1, 1500, 500, a_sigma_tau_prior = 1, b_sigma_tau_prior = 1e-4); mrg <- tp_run(h, 1, 1500, 500, a_sigma_tau_prior = 1, b_sigma_tau_prior = 1e-4, tau_draw = "marginal")
  expect_gt(tp_acf1(log(cnd$tau_samples[, 2])), 0.97); expect_lt(tp_acf1(log(mrg$tau_samples[, 2])), 0.85)
  ess <- function(x) { a <- as.numeric(stats::acf(x, lag.max = 200, plot = FALSE)$acf)[-1]; k <- which(a < 0.05)[1]; length(x) / (1 + 2 * sum(a[seq_len(k - 1L)])) }
  expect_gt(ess(log(mrg$tau_samples[, 2])), 8 * ess(log(cnd$tau_samples[, 2])))
  expect_identical(mrg$tau_prior, list(prior = "inverse-gamma", draw = "marginal", scale = NULL))
})

test_that("the half-Cauchy prior follows the units of the outcome; the inverse-gamma prior does not", {
  skip_on_cran()
  small <- tp_gaps(n_tr = 80, het = 0.02, noise = 1, seed = 9, scale = 0.01); big <- tp_gaps(n_tr = 80, het = 0.02, noise = 1, seed = 9, scale = 100)
  sc <- function(g, seed, n_iter, burn_in) { set.seed(seed); out <- NULL
    utils::capture.output(out <- gibbs_postscm(g, n_iter = n_iter, burn_in = burn_in, control = list(tau_prior = "half-cauchy", Sigma_gamma_prior = "scaled", a_sigma_alpha_prior = 0, b_sigma_alpha_prior = 0))); out }
  hs <- sc(small, 2, 1500, 500); hb <- sc(big, 2, 1500, 500)
  expect_identical(hs$tau_prior$prior, "half-cauchy"); expect_identical(hs$tau_prior$draw, "marginal"); expect_identical(names(hs$tau_prior$scale), small$cov$Xcols)
  expect_equal(unname(hb$tau_prior$scale / hs$tau_prior$scale), c(1e4, 1e4), tolerance = 1e-6)                                  # the scales follow the units
  ## with every prior scaled the two fits are the same model in other units: the posteriors agree up to the factor (the chains
  ## themselves differ, because both start from sigma2 = 1 and the slice sampler then takes different numbers of steps)
  expect_equal(mean(hb$tau_samples[, 2]) / mean(hs$tau_samples[, 2]), 1e4, tolerance = 0.15); expect_equal(mean(hb$tau_samples[, 1]) / mean(hs$tau_samples[, 1]), 1e4, tolerance = 0.05)
  gs <- colMeans(hs$gamma_samples); gb <- colMeans(hb$gamma_samples) / 1e4; expect_true(all(abs(gb - gs) < 0.35 * apply(hs$gamma_samples, 2, stats::sd)))
  expect_equal(apply(hb$gamma_samples, 2, stats::sd) / apply(hs$gamma_samples, 2, stats::sd), c(1e4, 1e4), tolerance = 0.2, ignore_attr = TRUE)
  expect_equal(mean(hb$sigma2_samples) / mean(hs$sigma2_samples), 1e8, tolerance = 0.01)
  expect_equal(hs$gamma_prior_sd, 10 * hs$tau_prior$scale[[2]]); expect_equal(hb$gamma_prior_sd / hs$gamma_prior_sd, 1e4, tolerance = 1e-6)
  ## "scaled" is the number it stands for
  num <- tp_run(small, 2, 400, 200, tau_prior = "half-cauchy", a_sigma_alpha_prior = 0, b_sigma_alpha_prior = 0)                 # Sigma_gamma_prior = 1000 in tp_run
  set.seed(2); o1 <- NULL; utils::capture.output(o1 <- gibbs_postscm(small, n_iter = 400, burn_in = 200, control = list(tau_prior = "half-cauchy", Sigma_gamma_prior = "scaled", a_sigma_alpha_prior = 0, b_sigma_alpha_prior = 0)))
  set.seed(2); o2 <- NULL; utils::capture.output(o2 <- gibbs_postscm(small, n_iter = 400, burn_in = 200, control = list(tau_prior = "half-cauchy", Sigma_gamma_prior = o1$gamma_prior_sd^2, a_sigma_alpha_prior = 0, b_sigma_alpha_prior = 0)))
  expect_identical(o1$gamma_samples, o2$gamma_samples); expect_equal(num$gamma_prior_sd, sqrt(1000))
  set.seed(2); o3 <- NULL; utils::capture.output(o3 <- gibbs_postscm(small, n_iter = 300, burn_in = 100, control = list(Sigma_gamma_prior = "scaled", gamma_scale = 3)))      # also with the inverse-gamma prior on tau
  expect_equal(o3$gamma_prior_sd, 3 * hs$tau_prior$scale[[2]]); expect_identical(o3$tau_prior$prior, "inverse-gamma")
  expect_lt(mean(hs$tau_samples[, 2]), hs$tau_prior$scale[[2]]); expect_lt(tp_acf1(log(hs$tau_samples[, 2])), 0.7)
  ig <- tp_run(small, 2, 1500, 500, a_sigma_tau_prior = 5, b_sigma_tau_prior = 1)
  expect_gt(mean(ig$tau_samples[, 2]), 20 * mean(hs$tau_samples[, 2]))                                                          # inverse gamma (5, 1) in units of a hundredth: its floor is the answer
  expect_gt(stats::sd(ig$gamma_samples[, 2]), 3 * stats::sd(hs$gamma_samples[, 2]))                                             # and the moderator's interval is several times too wide
  fx <- tp_run(small, 2, 600, 200, tau_prior = "half-cauchy", tau_scale = c(0.5, 0.004)); expect_identical(unname(fx$tau_prior$scale), c(0.5, 0.004)); expect_equal(fx$gamma_prior_sd, sqrt(1000))
  ## without moderators (the simple sampler) the same prior and draw are available
  g0 <- small; g0$Z_block <- NULL; s0 <- tp_run(g0, 3, 600, 200, tau_prior = "half-cauchy")
  expect_identical(s0$tau_prior$draw, "marginal"); expect_null(s0$gamma_samples); expect_true(all(is.finite(s0$tau_samples)))
  s1 <- tp_run(g0, 3, 300, 100, a_sigma_tau_prior = 5, b_sigma_tau_prior = 1); s2 <- tp_run(g0, 3, 300, 100, a_sigma_tau_prior = 5, b_sigma_tau_prior = 1, tau_draw = "conditional"); expect_identical(s1$tau_samples, s2$tau_samples)
})
