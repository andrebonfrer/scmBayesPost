# rMVNormCovariance() must return draws with the covariance it is given. Up to 0.4.9 it returned
# covariance R R' for Sigma = R'R (R the upper Cholesky factor), which differs from Sigma whenever
# Sigma is not diagonal; the second-level coefficients of the moderator samplers were drawn with it.

test_that("rMVNormCovariance() maps standard normals through a factor F with F'F = Sigma", {
  Sigma <- matrix(c(4, 1.9, -0.6,  1.9, 1, -0.2,  -0.6, -0.2, 2), 3, 3); mu <- c(1, -2, 0.5)
  set.seed(3); X <- rMVNormCovariance(4L, mu = mu, Sigma = Sigma)
  set.seed(3); Z <- matrix(stats::rnorm(4 * 3), nrow = 4)
  Fm <- solve(Z[1:3, ], sweep(X, 2, mu)[1:3, ])        # X - mu = Z F: three draws give F, the fourth checks it
  expect_equal(crossprod(Fm), Sigma, tolerance = 1e-6, ignore_attr = TRUE)
  expect_equal(sweep(X, 2, mu)[4, ], as.numeric(Z[4, ] %*% Fm), tolerance = 1e-8)
  # a single draw comes back as a vector, with the same mapping
  set.seed(3); x1 <- rMVNormCovariance(1L, mu = mu, Sigma = Sigma)
  set.seed(3); z1 <- stats::rnorm(3)
  expect_equal(x1 - mu, as.numeric(z1 %*% Fm), tolerance = 1e-8)
})

test_that("draws of rMVNormCovariance() have the covariance asked for", {
  skip_on_cran()
  Sigma <- matrix(c(4, 1.9, 1.9, 1), 2, 2)             # correlation 0.95
  set.seed(1); X <- rMVNormCovariance(200000L, mu = c(0, 0), Sigma = Sigma)
  expect_lt(max(abs(stats::cov(X) - Sigma)), 0.05)     # the faulty version gave variances 4.90 and 0.10
  expect_lt(max(abs(colMeans(X))), 0.02)
})

test_that("the second-level coefficients are drawn from their stated conditional distribution", {
  skip_on_cran()
  # a panel with 30 treated units, a 0/1 moderator and a continuous one that is correlated with it
  set.seed(5); n_tr <- 30; n_dn <- 40; Tn <- 50
  ids <- seq_len(n_tr + n_dn); tt <- c(sample(25:35, n_tr, TRUE), rep(NA, n_dn))
  d <- data.table::CJ(customer_id = ids, wID = seq_len(Tn))
  grp <- rep(c(0, 1), length.out = length(ids)); z1 <- stats::rnorm(length(ids)) + 1.2 * grp
  d[, `:=`(grp = grp[customer_id], z1 = z1[customer_id], tt = tt[customer_id])]
  d[, budgetdummy := as.integer(!is.na(tt) & wID >= tt)]
  d[, y := 10 + stats::rnorm(length(ids))[customer_id] + stats::rnorm(.N) + (-0.5 + 0.4 * grp + 0.2 * z1) * budgetdummy]
  d[, tt := NULL]
  tr <- as.character(ids[seq_len(n_tr)]); dn <- as.character(ids[-seq_len(n_tr)])
  W <- matrix(0, length(ids), n_tr, dimnames = list(as.character(ids), tr))
  for (j in seq_len(n_tr)) { w <- stats::runif(n_dn); W[dn, j] <- w / sum(w) }
  g <- prepare_data_general(dta = d, W = W, y_name = "y", f.X = y ~ 1 + budgetdummy, f.Z = budgetdummy ~ grp + z1,
                            id_col = "customer_id", time_col = "wID", tr_col = "budgetdummy", treat_type = "binary",
                            second_stage = "moderators", first_stage = "none", verbose = FALSE)
  prior_var <- 1000
  Z <- g$Z_block; G <- ncol(Z); K <- length(g$cov$Xcols); J <- g$cov$J0; k <- g$cov$intX
  expect_gt(abs(stats::cor(Z[, 2], Z[, 3])), 0.3)      # the design is not orthogonal, or the test could not tell
  # Under either scheme gamma and the unit effects of draw s are one draw from their joint distribution given the spread of
  # draw s - 1 (the marginal scheme draws gamma first, the conditional one the unit effects), so given the unit effects
  # gamma is N(m, V): e = R^-T (gamma - m) is standard normal when V = R'R is the covariance the sampler states
  for (scheme in c("marginal", "conditional")) {
    set.seed(7); utils::capture.output(post <- gibbs_postscm(g, n_iter = 1700, burn_in = 200,
      control = list(Sigma_gamma_prior = prior_var, a_sigma_tau_prior = 5, b_sigma_tau_prior = 1, gamma_draw = scheme)))
    B <- post$beta_samples[, (seq_len(J) - 1L) * K + k, drop = FALSE]; tau <- post$tau_samples[, k]; S <- nrow(B)
    e <- t(vapply(2:S, function(s) {
      V <- solve(crossprod(Z) / tau[s - 1]^2 + diag(1 / prior_var, G))
      m <- V %*% (crossprod(Z, B[s, ]) / tau[s - 1]^2)
      as.numeric(backsolve(chol(V), post$gamma_samples[s, ] - m, transpose = TRUE))
    }, numeric(G)))
    expect_lt(max(abs(stats::cov(e) - diag(G))), 0.15, label = paste(scheme, "scheme: largest deviation of the covariance from the identity"))
    expect_lt(max(abs(colMeans(e))), 0.1, label = paste(scheme, "scheme: largest mean"))
    # and so the average of the fitted second level differs from the average unit effect by noise of variance tau^2 / J
    zbar <- colMeans(Z); gap <- as.numeric(post$gamma_samples %*% zbar) - rowMeans(B)
    expect_equal(stats::sd(gap[-1]), sqrt(mean(tau[-S]^2) / J), tolerance = 0.12, label = paste(scheme, "scheme: sd of the gap"))
  }
})
