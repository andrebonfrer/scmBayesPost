# =============================================================================
#  scmBayesPost — Gibbs samplers (list-based, no X_block materialisation)
#
#  All samplers operate on X_list / y_list / w_list from gdata directly.
#  X_block (157M+ rows) is never constructed. Per-unit [K x K] systems
#  are solved independently, collapsing to scalar arithmetic for K=1.
#
#  Contents
#  --------
#  resolve_sampler_control()
#  gibbs_postscm()                      dispatcher
#  gibbs_sampling_simple()              no first stage, no moderators
#  gibbs_sampling_moderators()          second-stage moderators only
#  gibbs_sampling_selection()           Bayesian probit first stage
#  gibbs_sampling_selection_moderators() first stage + moderators
#  .precompute_unit_stats()             precompute XtWX, XtWy per unit
#  .sample_beta_units()                 sample beta unit by unit
#  .compute_wss()                       weighted sum of squares
#  .sample_z_star()                     fast truncated normal sampler
# =============================================================================


# -----------------------------------------------------------------------------
#' Resolve sampler control parameters
#' @keywords internal
resolve_sampler_control <- function(control = NULL, has_Z = FALSE) {
  defaults <- list(
    Sigma_gamma_prior   = 10,
    mu_gamma_prior      = NULL,
    a_sigma_alpha_prior = 2,
    b_sigma_alpha_prior = 2,
    a_sigma_tau_prior   = 2,
    b_sigma_tau_prior   = 2,
    mu_delta_prior      = NULL,
    Sigma_delta_prior   = NULL,
    sigma2_rho_prior    = 10,
    gamma_draw          = "marginal"
  )
  if (is.null(control)) return(defaults)
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown) > 0)
    stop(sprintf("Unknown control parameter(s): %s",
                 paste(unknown, collapse = ", ")), call. = FALSE)
  out <- utils::modifyList(defaults, control)
  if (!is.character(out$gamma_draw) || length(out$gamma_draw) != 1L || !out$gamma_draw %in% c("marginal", "conditional"))
    stop("control$gamma_draw must be \"marginal\" or \"conditional\".", call. = FALSE)
  out
}


# -----------------------------------------------------------------------------
#' Precompute per-unit sufficient statistics
#'
#' Computes X_j'W_j X_j and X_j'W_j y_j for each unit j. Called once before
#' the Gibbs loop (XtWX never changes; XtWy is recomputed each iteration
#' via .compute_XtWy_units when y_tilde changes).
#'
#' @param X_list List of J0 matrices \[n_j x K\].
#' @param w_list List of J0 weight vectors \[n_j\].
#' @param y_list List of J0 outcome vectors \[n_j\]. NULL for XtWX only.
#' @param K      Integer. Covariates per unit.
#' @param J0     Integer. Number of treated units.
#'
#' @return List with XtWX (list of J0 \[K x K\] matrices) and optionally
#'   XtWy (list of J0 \[K\] vectors).
#' @keywords internal
.precompute_unit_stats <- function(X_list, w_list, y_list = NULL, K, J0) {
  XtWX <- vector("list", J0)
  XtWy <- if (!is.null(y_list)) vector("list", J0) else NULL

  for (j in seq_len(J0)) {
    Xj <- X_list[[j]]
    wj <- w_list[[j]]
    if (K == 1L) {
      xj        <- as.numeric(Xj)
      XtWX[[j]] <- sum(wj * xj^2)           # scalar
      if (!is.null(y_list))
        XtWy[[j]] <- sum(wj * xj * y_list[[j]])  # scalar
    } else {
      WXj       <- wj * Xj
      XtWX[[j]] <- crossprod(Xj, WXj)       # [K x K]
      if (!is.null(y_list))
        XtWy[[j]] <- as.numeric(crossprod(Xj, wj * y_list[[j]]))  # [K]
    }
  }
  list(XtWX = XtWX, XtWy = XtWy)
}


# -----------------------------------------------------------------------------
#' Compute XtWy per unit for current y_tilde
#' @keywords internal
.compute_XtWy_units <- function(X_list, w_list, y_tilde_list, K, J0) {
  XtWy <- vector("list", J0)
  for (j in seq_len(J0)) {
    Xj <- X_list[[j]]
    wj <- w_list[[j]]
    yj <- y_tilde_list[[j]]
    XtWy[[j]] <- if (K == 1L) sum(wj * as.numeric(Xj) * yj)
    else as.numeric(crossprod(Xj, wj * yj))
  }
  XtWy
}


# -----------------------------------------------------------------------------
#' Per-unit terms of the distribution of gamma with the unit coefficients integrated out
#'
#' With beta_j ~ N(e_k z_j'gamma, diag(tau^2)) and y_j | beta_j ~ N(X_j beta_j, sigma2 W_j^-1),
#' integrating beta_j out leaves, as a function of mu_j = z_j'gamma,
#' exp(mu_j d_j - mu_j^2 c_j / 2) with
#' c_j = 1/tau_k^2 - \[A_j^-1\]_kk / tau_k^4 and d_j = \[A_j^-1 X_j'W_j y_j\]_k / (sigma2 tau_k^2),
#' where A_j = X_j'W_j X_j / sigma2 + diag(1/tau^2) is the posterior precision of beta_j.
#' For K = 1 this is c_j = 1 / (v_j + tau^2) with v_j the sampling variance of the unit's
#' estimate: the precision with which unit j informs the second level.
#'
#' @inheritParams .sample_beta_units
#' @param k_tr Integer. Position of the treatment coefficient.
#' @return List with numeric vectors `c` and `d`, each of length J0.
#' @keywords internal
.unit_marginal_stats <- function(XtWX, XtWy, tau, sigma2, K, J0, k_tr) {
  tau_inv2 <- 1 / tau^2
  cc <- numeric(J0); dd <- numeric(J0)
  for (j in seq_len(J0)) {
    if (K == 1L) {
      a_j <- 1 / (XtWX[[j]] / sigma2 + tau_inv2)
      h_j <- a_j * XtWy[[j]] / sigma2
    } else {
      Ai_j <- chol2inv(chol(XtWX[[j]] / sigma2 + diag(tau_inv2, K)))
      a_j  <- Ai_j[k_tr, k_tr]
      h_j  <- sum(Ai_j[k_tr, ] * XtWy[[j]]) / sigma2
    }
    cc[j] <- tau_inv2[k_tr] - a_j * tau_inv2[k_tr]^2
    dd[j] <- h_j * tau_inv2[k_tr]
  }
  list(c = pmax(cc, 0), d = dd)
}


# -----------------------------------------------------------------------------
#' Sample beta unit by unit (block-diagonal posterior)
#'
#' For K=1: each unit's posterior is scalar N(m_j, v_j) — no matrix ops.
#' For K>1: Cholesky of \[K x K\] per unit.
#'
#' @param XtWX      List of J0 \[K x K\] matrices (precomputed).
#' @param XtWy      List of J0 \[K\] vectors (current iteration).
#' @param tau       Numeric vector length K: current dispersion SDs.
#' @param sigma2    Scalar: current observation noise variance.
#' @param K         Integer.
#' @param J0        Integer.
#' @param prior_mean Optional list of J0 \[K\] vectors. Default NULL (zero).
#'
#' @return Numeric vector length K*J0.
#' @keywords internal
.sample_beta_units <- function(XtWX, XtWy, tau, sigma2, K, J0,
                               prior_mean = NULL) {
  tau_inv2 <- 1 / tau^2    # precision
  beta_out <- numeric(K * J0)

  for (j in seq_len(J0)) {
    pm_j <- if (is.null(prior_mean)) rep(0, K) else prior_mean[[j]]

    if (K == 1L) {
      # Scalar fast path — no matrix operations at all
      v_j <- 1 / (XtWX[[j]] / sigma2 + tau_inv2)
      m_j <- v_j * (XtWy[[j]] / sigma2 + tau_inv2 * pm_j)
      beta_out[j] <- stats::rnorm(1L, mean = m_j, sd = sqrt(v_j))
    } else {
      A_j  <- XtWX[[j]] / sigma2 + diag(tau_inv2, K)
      b_j  <- XtWy[[j]] / sigma2 + tau_inv2 * pm_j
      cA_j <- chol(A_j)
      Ai_j <- chol2inv(cA_j)
      mu_j <- as.numeric(Ai_j %*% b_j)
      beta_out[((j-1L)*K+1L):(j*K)] <-
        mu_j + as.numeric(backsolve(cA_j, stats::rnorm(K)))
    }
  }
  beta_out
}


# -----------------------------------------------------------------------------
#' Scales for the half-Cauchy prior on the dispersions, taken from the data
#'
#' For each unit-level coefficient, the standard deviation across units of the unit's own
#' weighted least-squares estimate. Those estimates scatter by their sampling error on top of
#' the dispersion itself, so this is an upper bound on tau in the units of the coefficient: a
#' half-Cauchy prior with this scale is close to flat over the values tau can take and does not
#' pull it up or down. Units whose own design is singular are left out. A coefficient for which
#' fewer than three units give an estimate, or all estimates coincide, gets the scale 1.
#'
#' @inheritParams .sample_beta_units
#' @return Numeric vector of length K.
#' @keywords internal
.tau_auto_scale <- function(XtWX, XtWy, K, J0) {
  est <- matrix(NA_real_, J0, K)
  for (j in seq_len(J0)) {
    if (K == 1L) {
      if (is.finite(XtWX[[j]]) && XtWX[[j]] > 0) est[j, 1L] <- XtWy[[j]] / XtWX[[j]]
    } else {
      S <- XtWX[[j]]
      if (all(is.finite(S)) && rcond(S) > 1e-10) est[j, ] <- solve(S, XtWy[[j]])
    }
  }
  out <- apply(est, 2L, function(v) {
    v <- v[is.finite(v)]
    s <- if (length(v) >= 3L) stats::sd(v) else NA_real_
    if (is.finite(s) && s > 0) s else 1
  })
  as.numeric(out)
}


# -----------------------------------------------------------------------------
#' Log prior density of u = log(tau^2), up to a constant
#'
#' Half-Cauchy(A) on tau: u / 2 - log(1 + exp(u) / A^2). Inverse gamma (a, b) on tau^2:
#' -a u - b exp(-u). Both include the Jacobian of the change of variable.
#' @keywords internal
.tau_logprior <- function(prior, a = NULL, b = NULL, scale = NULL) {
  if (prior == "half-cauchy") {
    A2 <- scale^2
    function(u) u / 2 - log1p(exp(u) / A2)
  } else {
    function(u) -a * u - b * exp(-u)
  }
}


# -----------------------------------------------------------------------------
#' One draw from a density on the line by slice sampling
#'
#' Stepping out and shrinkage (Neal, 2003, Annals of Statistics 31, 705-767). `f` is the log
#' density up to a constant; `x0` the current value, which must have a finite `f`.
#' @keywords internal
.slice_sample_1d <- function(f, x0, w = 1.5, m = 40L, lower = -Inf, upper = Inf) {
  y <- f(x0) - stats::rexp(1L)
  L <- x0 - stats::runif(1L) * w
  R <- L + w
  J <- floor(stats::runif(1L) * m)
  K <- (m - 1L) - J
  while (J > 0 && L > lower && f(L) > y) { L <- L - w; J <- J - 1L }
  while (K > 0 && R < upper && f(R) > y) { R <- R + w; K <- K - 1L }
  L <- max(L, lower); R <- min(R, upper)
  for (i in seq_len(200L)) {
    x1 <- stats::runif(1L, L, R)
    if (f(x1) >= y) return(x1)
    if (x1 < x0) L <- x1 else R <- x1
  }
  x0
}


# -----------------------------------------------------------------------------
#' Draw one dispersion with its coefficient integrated out, then the coefficient
#'
#' Given the other coefficients of each unit, sigma2 and the prior mean `m_j` of coefficient k,
#' the data inform `beta_jk` through `exp(q_j * beta - p_j * beta^2 / 2)`, where `p_j` is
#' element (k, k) of `X_j'W_j X_j` divided by sigma2, and `q_j` is element k of `X_j'W_j y_j`
#' minus the sum over the other coefficients l of element (k, l) of `X_j'W_j X_j` times
#' `beta_jl`, divided by sigma2. Integrating `beta_jk ~ N(m_j, tau_k^2)` out leaves, as a
#' function of `t = tau_k^2`, the term
#' `(1 + p_j t)^(-1/2) * exp((q_j^2 t + 2 q_j m_j - p_j m_j^2) / (2 (1 + p_j t)))` per unit,
#' which is finite and smooth down to t = 0. tau_k^2 is drawn from the product of these terms
#' and its prior by slice sampling on log(tau_k^2), and beta_.k is then drawn given the new
#' tau_k: one draw of the pair (tau_k, beta_.k) from their joint conditional distribution.
#' Unlike the draw of tau_k given beta_.k, this does not tie tau_k to the current scatter of
#' the unit coefficients, which is what makes that draw crawl when tau_k is small next to the
#' sampling error of a unit's coefficient.
#'
#' @param k        Integer. The coefficient.
#' @param bmat     \[J0 x K\] matrix of current unit coefficients.
#' @param tau_k    Current tau_k.
#' @param sigma2   Current sigma2.
#' @param m        Prior mean of coefficient k: a vector of length J0, or 0.
#' @param Sarr     \[J0 x K x K\] array of X_j'W_j X_j.
#' @param XtWy_mat \[J0 x K\] matrix of X_j'W_j y_j.
#' @param logprior Function of u = log(tau_k^2), from `.tau_logprior()`.
#' @return List with `tau` (scalar) and `beta` (length J0, the new column k of `bmat`).
#' @keywords internal
.tau_block_marginal <- function(k, bmat, tau_k, sigma2, m, Sarr, XtWy_mat, logprior) {
  tm <- .tau_unit_terms(k, bmat, sigma2, m, Sarr, XtWy_mat)
  lp <- function(u) .tau_marginal_loglik(exp(u), tm) + logprior(u)
  u0 <- min(max(2 * log(tau_k), -79), 79)
  u  <- .slice_sample_1d(lp, u0, lower = -80, upper = 80)
  t2 <- exp(u)
  prec <- tm$p + 1 / t2
  list(tau = exp(u / 2), beta = (tm$q + m / t2) / prec + stats::rnorm(nrow(bmat)) / sqrt(prec))
}

# p_j and q_j of the unit's information on coefficient k given its other coefficients, and the
# two per-unit terms of the marginal likelihood of tau_k^2 that do not change with it.
.tau_unit_terms <- function(k, bmat, sigma2, m, Sarr, XtWy_mat) {
  J0 <- nrow(bmat); K <- ncol(bmat)
  skk <- Sarr[, k, k]
  p <- skk / sigma2
  cross <- if (K == 1L) 0 else rowSums(matrix(Sarr[, k, ], J0, K) * bmat) - skk * bmat[, k]
  q <- (XtWy_mat[, k] - cross) / sigma2
  list(p = p, q = q, A = q^2, B = 2 * q * m - p * m^2)
}

# Log of the likelihood of t2 = tau_k^2 with coefficient k integrated out, up to a constant.
.tau_marginal_loglik <- function(t2, tm) {
  den <- 1 + tm$p * t2
  sum(-0.5 * log(den) + 0.5 * (tm$A * t2 + tm$B) / den)
}


# -----------------------------------------------------------------------------
#' Stop where the half-Cauchy prior and the marginal draw of tau are not available
#' @keywords internal
.tau_default_only <- function(ctrl) {
  if (ctrl$tau_prior != "inverse-gamma" || ctrl$tau_draw != "conditional")
    stop("The samplers with a selection stage draw tau given the unit coefficients, under the ",
         "inverse-gamma prior: control$tau_prior = \"half-cauchy\" and control$tau_draw = ",
         "\"marginal\" are for the samplers without a first stage.", call. = FALSE)
  if (identical(ctrl$Sigma_gamma_prior, "scaled"))
    stop("control$Sigma_gamma_prior = \"scaled\" is for the moderator sampler without a first stage: ",
         "give the prior variance as a number here.", call. = FALSE)
  invisible(NULL)
}


# -----------------------------------------------------------------------------
#' What the marginal draw of tau needs, computed once
#' @keywords internal
.tau_setup <- function(ctrl, XtWX, XtWy, K, J0, Xcols = NULL) {
  out <- list(prior = ctrl$tau_prior, draw = ctrl$tau_draw, scale = NULL)
  if (ctrl$tau_prior == "half-cauchy") {
    sc <- if (is.null(ctrl$tau_scale)) .tau_auto_scale(XtWX, XtWy, K, J0) else as.numeric(ctrl$tau_scale)
    if (!length(sc) %in% c(1L, K))
      stop(sprintf("control$tau_scale has %d values: give one, or one per unit-level coefficient (%d).",
                   length(sc), K), call. = FALSE)
    out$scale <- stats::setNames(rep_len(sc, K), Xcols)
  }
  if (ctrl$tau_draw == "marginal") {
    out$Sarr <- array(0, c(J0, K, K))
    for (j in seq_len(J0)) out$Sarr[j, , ] <- XtWX[[j]]
    out$XtWy_mat <- matrix(unlist(XtWy), J0, K, byrow = TRUE)
    out$logprior <- lapply(seq_len(K), function(k)
      .tau_logprior(ctrl$tau_prior, ctrl$a_sigma_tau_prior, ctrl$b_sigma_tau_prior, out$scale[k]))
  }
  out
}


# -----------------------------------------------------------------------------
#' Weighted sum of squared residuals (for sigma2 update)
#' @keywords internal
.compute_wss <- function(X_list, w_list, y_list, beta_bd, K, J0,
                         nu_list = NULL, rho = 0) {
  wss <- 0
  for (j in seq_len(J0)) {
    bj  <- beta_bd[((j-1L)*K+1L):(j*K)]
    Xj  <- X_list[[j]]
    rj  <- y_list[[j]] - if (K == 1L) as.numeric(Xj) * bj
    else as.numeric(Xj %*% bj)
    if (!is.null(nu_list)) rj <- rj - rho * nu_list[[j]]
    wss <- wss + sum(w_list[[j]] * rj^2)
  }
  wss
}


# -----------------------------------------------------------------------------
#' Fast truncated normal sampler (inverse-CDF, no ifelse dispatch)
#' @keywords internal
.sample_z_star <- function(eta, d_vec, treat_idx, ctrl_idx) {
  z <- numeric(length(eta))
  if (length(treat_idx) > 0L) {
    mu_t <- eta[treat_idx]
    p_lo <- stats::pnorm(-mu_t)
    u    <- stats::runif(length(treat_idx), min = p_lo, max = 1)
    z[treat_idx] <- mu_t + stats::qnorm(u)
  }
  if (length(ctrl_idx) > 0L) {
    mu_c <- eta[ctrl_idx]
    p_hi <- stats::pnorm(-mu_c)
    u    <- stats::runif(length(ctrl_idx), min = 0, max = p_hi)
    z[ctrl_idx] <- mu_c + stats::qnorm(u)
  }
  z
}


# =============================================================================
#' Gibbs sampler dispatcher
#'
#' @param gdata   Output from prepare_data_general().
#' @param n_iter  Integer. Total Gibbs iterations.
#' @param burn_in Integer. Burn-in iterations discarded.
#' @param control Optional list of prior/control parameters: `Sigma_gamma_prior`,
#'   `mu_gamma_prior`, `a_sigma_alpha_prior`, `b_sigma_alpha_prior`, `a_sigma_tau_prior`,
#'   `b_sigma_tau_prior`, and `gamma_draw`: how the moderator sampler draws the second-level
#'   coefficients, `"marginal"` (default: with the unit coefficients integrated out, which
#'   mixes well whatever the size of tau) or `"conditional"` (given the unit coefficients, the
#'   scheme up to 0.4.9; its draws of the level of the effects are almost perfectly
#'   autocorrelated when tau is small next to the sampling error of a unit's effect).
#'   `Sigma_gamma_prior` is the prior variance of the second-level coefficients (one number, or
#'   one per column of the moderator matrix), or `"scaled"`: the square of `gamma_scale`
#'   (default 10) times the data's scale for the treatment coefficient, see the section below.
#'   `a_sigma_alpha_prior = 0, b_sigma_alpha_prior = 0` gives the residual variance the prior
#'   1 / sigma2, which has no scale. For the dispersions tau: `tau_prior`, `tau_scale` and
#'   `tau_draw`.
#'
#' @section The prior on the dispersions:
#' Each unit-level coefficient k has a dispersion tau_k: the standard deviation of the units'
#' coefficients around their prior mean (zero, or for the treatment coefficient what the
#' moderators predict).
#'
#' `tau_prior = "inverse-gamma"` (the default, as before) puts an inverse gamma
#' (`a_sigma_tau_prior`, `b_sigma_tau_prior`) on tau_k^2. Its scale is in the units of the
#' outcome and is the same for every coefficient, so it means different things for different
#' outcomes. With J0 units it keeps the posterior mean of tau_k^2 above about
#' b / (a - 1 + J0 / 2) whatever the data say, which for an outcome measured in small units can
#' be many times the dispersion the data support; the second-level intervals are then too wide.
#'
#' `tau_prior = "half-cauchy"` puts a half-Cauchy prior on tau_k itself, with a scale per
#' coefficient: `tau_scale` (one number, or one per coefficient), or, when that is `NULL`, the
#' standard deviation across units of each unit's own weighted least-squares estimate of the
#' coefficient. That standard deviation is an upper bound on tau_k in the coefficient's own
#' units, so the prior is close to flat over the values tau_k can take, has no floor, and does
#' not depend on the units of the outcome. The scales used are returned as `tau_prior$scale`.
#'
#' `tau_draw` says how tau_k is drawn. `"conditional"` draws it given the unit coefficients
#' (the scheme up to 0.4.10, and the default with the inverse-gamma prior, so that existing
#' fits are reproduced). When tau_k is small next to the sampling error of a unit's
#' coefficient, that draw is tied to the current scatter of the unit coefficients and moves by
#' a few percent per iteration: a chain of ordinary length does not cover its posterior.
#' `"marginal"` (the default with the half-Cauchy prior, and available with the inverse-gamma
#' prior) draws tau_k with coefficient k of every unit integrated out, by slice sampling on
#' log(tau_k^2), and then draws that coefficient again given the new tau_k. Both schemes have
#' the same posterior. The samplers with a selection stage keep the conditional draw and the
#' inverse-gamma prior.
#'
#' @section Priors that do not depend on the units of the outcome:
#' The defaults are in the outcome's own units: the inverse gamma on tau^2, the normal prior on
#' the second-level coefficients (`Sigma_gamma_prior`, a variance) and the inverse gamma (2, 2)
#' on sigma2. A prior that is vague for one outcome is informative for another: a prior variance
#' of 1000 is flat for a coefficient of a few hundredths and shrinks one whose standard error is
#' 20 by more than a quarter, and the inverse gamma (2, 2) on sigma2 matters once the residual
#' variance times the number of observations is not large next to 4.
#' `control = list(tau_prior = "half-cauchy", Sigma_gamma_prior = "scaled",
#' a_sigma_alpha_prior = 0, b_sigma_alpha_prior = 0)` takes every scale from the data: the same
#' model for an outcome and for a multiple of it. `"scaled"` assumes moderators on a unit scale
#' (standardised, or 0/1): a coefficient of ten times the spread of the units' own estimates
#' is then far beyond what the data could support.
#'
#' @return List of posterior draw matrices. Without a selection stage also `tau_prior`: a list
#'   with the prior family (`prior`), the way tau was drawn (`draw`) and the half-Cauchy scales
#'   (`scale`, `NULL` under the inverse-gamma prior); with moderators also `gamma_prior_sd`,
#'   the prior standard deviation of the second-level coefficients that was used.
#' @export
gibbs_postscm <- function(gdata,
                          n_iter  = 1000,
                          burn_in = 500,
                          control = NULL) {

  if (is.null(gdata$cov))
    stop("gdata$cov missing.", call. = FALSE)
  if (is.null(gdata$cov$intX))
    stop("gdata$cov$intX not set.", call. = FALSE)

  has_Z  <- !is.null(gdata$Z_block)
  has_fs <- !is.null(gdata$first_stage) &&
    isTRUE(gdata$cov$first_stage == "selection_probit_bayes")
  M      <- if (!is.null(gdata$cov$M)) gdata$cov$M else 1L

  ctrl <- resolve_sampler_control(control = control, has_Z = has_Z)

  if (M == 1L && has_fs && has_Z)
    return(gibbs_sampling_selection_moderators(gdata, n_iter, burn_in, ctrl))
  if (M == 1L && has_fs && !has_Z)
    return(gibbs_sampling_selection(gdata, n_iter, burn_in, ctrl))
  if (M == 1L && !has_Z)
    return(gibbs_sampling_simple(gdata, n_iter, burn_in, ctrl))
  if (M == 1L && has_Z)
    return(gibbs_sampling_moderators(gdata, n_iter, burn_in, ctrl))
  if (M > 1L)
    stop("Multi-outcome model not yet implemented.", call. = FALSE)

  stop("Unhandled model configuration.", call. = FALSE)
}


# =============================================================================
#' Gibbs sampler — no first stage, no moderators
#' @keywords internal
gibbs_sampling_simple <- function(gdata, n_iter = 1000, burn_in = 500,
                                  control = NULL) {
  ctrl <- resolve_sampler_control(control, has_Z = FALSE)

  X_list <- gdata$X_list
  y_list <- gdata$y_list
  w_list <- gdata$w_list
  K      <- length(gdata$cov$Xcols)
  J0     <- gdata$cov$J0

  a_sa <- ctrl$a_sigma_alpha_prior; b_sa <- ctrl$b_sigma_alpha_prior
  a_st <- ctrl$a_sigma_tau_prior;   b_st <- ctrl$b_sigma_tau_prior

  # Precompute XtWX once (fixed); XtWy also fixed (y never changes here)
  pre    <- .precompute_unit_stats(X_list, w_list, y_list, K, J0)
  XtWX   <- pre$XtWX
  XtWy0  <- pre$XtWy   # fixed — no rho/nu in this sampler
  N_total <- sum(sapply(w_list, function(w) sum(w > 0)))   # rows with positive weight: zero-weight rows carry no information

  beta_bd <- numeric(K * J0)
  sigma2  <- 1
  tau     <- rep(1, K)
  ts      <- .tau_setup(ctrl, XtWX, XtWy0, K, J0, gdata$cov$Xcols)
  if (!is.null(ts$scale)) tau <- as.numeric(ts$scale)

  n_save         <- n_iter - burn_in
  beta_samples   <- matrix(0, n_save, K * J0)
  sigma2_samples <- numeric(n_save)
  tau_samples    <- matrix(0, n_save, K)

  pb <- utils::txtProgressBar(min = 0, max = n_iter, style = 3)

  for (iter in seq_len(n_iter)) {

    # beta
    beta_bd <- .sample_beta_units(XtWX, XtWy0, tau, sigma2, K, J0)

    # sigma2
    wss    <- .compute_wss(X_list, w_list, y_list, beta_bd, K, J0)
    sigma2 <- 1 / stats::rgamma(1, shape = a_sa + N_total / 2,
                                rate  = b_sa + wss / 2)

    # tau
    bmat <- matrix(beta_bd, ncol = K, byrow = TRUE)
    if (ts$draw == "conditional") {
      for (k in seq_len(K))
        tau[k] <- sqrt(1 / stats::rgamma(1,
                                         shape = a_st + J0 / 2,
                                         rate  = b_st + sum(bmat[, k]^2) / 2))
    } else {
      # each tau with its coefficient integrated out, then that coefficient given the new tau
      for (k in seq_len(K)) {
        blk <- .tau_block_marginal(k, bmat, tau[k], sigma2, 0, ts$Sarr, ts$XtWy_mat, ts$logprior[[k]])
        tau[k] <- blk$tau; bmat[, k] <- blk$beta
      }
      beta_bd <- as.numeric(t(bmat))
    }

    if (iter > burn_in) {
      s <- iter - burn_in
      beta_samples[s, ] <- beta_bd
      sigma2_samples[s] <- sigma2
      tau_samples[s, ]  <- tau
    }
    utils::setTxtProgressBar(pb, iter)
  }
  close(pb)
  colnames(tau_samples) <- gdata$cov$Xcols

  list(beta_samples = beta_samples, sigma2_samples = sigma2_samples,
       tau_samples  = tau_samples,
       tau_prior    = list(prior = ts$prior, draw = ts$draw, scale = ts$scale))
}


# =============================================================================
#' Gibbs sampler — second-stage moderators, no first stage
#'
#' Each iteration draws the second-level coefficients gamma, the unit coefficients beta, the
#' residual variance sigma2 and the dispersions tau. With `control$gamma_draw = "marginal"`
#' (the default from 0.4.10) gamma is drawn given tau and sigma2 with the unit coefficients
#' integrated out, and the unit coefficients are then drawn given gamma: one draw of
#' (gamma, beta) from their joint conditional distribution. With `"conditional"` (the scheme
#' up to 0.4.9) the unit coefficients are drawn given the previous gamma and gamma given
#' them. Both have the same posterior. The conditional scheme moves the level of the unit
#' effects by about tau / sqrt(J0) per iteration, so when tau is small next to the sampling
#' error of a unit's effect its draws are almost perfectly autocorrelated and a chain of
#' ordinary length covers a sliver of the posterior; the marginal scheme does not have this
#' dependence.
#' @keywords internal
gibbs_sampling_moderators <- function(gdata, n_iter = 1000, burn_in = 500,
                                      control = NULL) {
  ctrl <- resolve_sampler_control(control, has_Z = TRUE)
  gamma_draw <- ctrl$gamma_draw

  X_list <- gdata$X_list
  y_list <- gdata$y_list
  w_list <- gdata$w_list
  Z      <- gdata$Z_block
  K      <- length(gdata$cov$Xcols)
  J0     <- gdata$cov$J0
  G      <- ncol(Z)
  k_tr   <- gdata$cov$intX

  a_sa <- ctrl$a_sigma_alpha_prior; b_sa <- ctrl$b_sigma_alpha_prior
  a_st <- ctrl$a_sigma_tau_prior;   b_st <- ctrl$b_sigma_tau_prior

  mu_gamma_prior <- if (is.null(ctrl$mu_gamma_prior)) rep(0, G)
  else as.numeric(ctrl$mu_gamma_prior)

  pre   <- .precompute_unit_stats(X_list, w_list, NULL, K, J0)
  XtWX  <- pre$XtWX
  N_total <- sum(sapply(w_list, function(w) sum(w > 0)))   # rows with positive weight: zero-weight rows carry no information

  beta_bd <- numeric(K * J0)
  gamma   <- rep(0, G)
  sigma2  <- 1
  tau     <- rep(1, K)
  XtWy_0  <- .compute_XtWy_units(X_list, w_list, y_list, K, J0)
  ts      <- .tau_setup(ctrl, XtWX, XtWy_0, K, J0, gdata$cov$Xcols)
  if (!is.null(ts$scale)) tau <- as.numeric(ts$scale)

  # the prior variance of gamma: given, or scaled to the data's scale for the treatment coefficient
  gamma_var <- if (identical(ctrl$Sigma_gamma_prior, "scaled")) {
    s_tr <- if (!is.null(ts$scale) && is.null(ctrl$tau_scale)) ts$scale[[k_tr]] else .tau_auto_scale(XtWX, XtWy_0, K, J0)[k_tr]
    (ctrl$gamma_scale * s_tr)^2
  } else as.numeric(ctrl$Sigma_gamma_prior)
  Sigma_gamma_prior_inv <- diag(1 / gamma_var, G)

  n_save         <- n_iter - burn_in
  beta_samples   <- matrix(0, n_save, K * J0)
  gamma_samples  <- matrix(0, n_save, G)
  sigma2_samples <- numeric(n_save)
  tau_samples    <- matrix(0, n_save, K)

  pb <- utils::txtProgressBar(min = 0, max = n_iter, style = 3)

  for (iter in seq_len(n_iter)) {

    XtWy <- .compute_XtWy_units(X_list, w_list, y_list, K, J0)

    # gamma given tau and sigma2, the unit coefficients integrated out
    if (gamma_draw == "marginal") {
      ms      <- .unit_marginal_stats(XtWX, XtWy, tau, sigma2, K, J0, k_tr)
      V_gamma <- solve(crossprod(Z * ms$c, Z) + Sigma_gamma_prior_inv)
      rhs     <- as.numeric(crossprod(Z, ms$d)) +
        as.numeric(Sigma_gamma_prior_inv %*% mu_gamma_prior)
      gamma   <- rMVNormCovariance(1, mu = as.numeric(V_gamma %*% rhs),
                                   Sigma = V_gamma)
    }

    # Moderator prior mean: per-unit, only treatment covariate k_tr gets z_j'gamma
    z_gamma <- as.numeric(Z %*% gamma)   # [J0]
    pm_list <- lapply(seq_len(J0), function(j) {
      pm <- rep(0, K); pm[k_tr] <- z_gamma[j]; pm
    })

    # beta with moderator prior mean
    beta_bd <- .sample_beta_units(XtWX, XtWy, tau, sigma2, K, J0,
                                  prior_mean = pm_list)
    bmat    <- matrix(beta_bd, ncol = K, byrow = TRUE)
    beta_tr <- bmat[, k_tr]

    # gamma given the unit coefficients (the scheme up to 0.4.9)
    if (gamma_draw == "conditional") {
      V_gamma <- solve(crossprod(Z) / tau[k_tr]^2 + Sigma_gamma_prior_inv)
      rhs     <- as.numeric(crossprod(Z, beta_tr)) / tau[k_tr]^2 +
        as.numeric(Sigma_gamma_prior_inv %*% mu_gamma_prior)
      gamma   <- rMVNormCovariance(1, mu = as.numeric(V_gamma %*% rhs),
                                   Sigma = V_gamma)
    }

    # sigma2
    wss    <- .compute_wss(X_list, w_list, y_list, beta_bd, K, J0)
    sigma2 <- 1 / stats::rgamma(1, shape = a_sa + N_total / 2,
                                rate  = b_sa + wss / 2)

    # tau — moderator-adjusted residuals for treatment covariate
    z_gamma <- as.numeric(Z %*% gamma)
    if (ts$draw == "conditional") {
      for (k in seq_len(K)) {
        centered <- bmat[, k] - if (k == k_tr) z_gamma else 0
        tau[k]   <- sqrt(1 / stats::rgamma(1,
                                           shape = a_st + J0 / 2,
                                           rate  = b_st + sum(centered^2) / 2))
      }
    } else {
      # each tau with its coefficient integrated out, then that coefficient given the new tau
      for (k in seq_len(K)) {
        blk <- .tau_block_marginal(k, bmat, tau[k], sigma2, if (k == k_tr) z_gamma else 0,
                                   ts$Sarr, ts$XtWy_mat, ts$logprior[[k]])
        tau[k] <- blk$tau; bmat[, k] <- blk$beta
      }
      beta_bd <- as.numeric(t(bmat))
    }

    if (iter > burn_in) {
      s <- iter - burn_in
      beta_samples[s, ]  <- beta_bd
      gamma_samples[s, ] <- as.numeric(gamma)
      sigma2_samples[s]  <- sigma2
      tau_samples[s, ]   <- tau
    }
    utils::setTxtProgressBar(pb, iter)
  }
  close(pb)
  colnames(gamma_samples) <- colnames(Z)
  colnames(tau_samples)   <- gdata$cov$Xcols

  list(beta_samples = beta_samples, gamma_samples = gamma_samples,
       sigma2_samples = sigma2_samples, tau_samples = tau_samples,
       tau_prior = list(prior = ts$prior, draw = ts$draw, scale = ts$scale),
       gamma_prior_sd = sqrt(gamma_var))
}


# =============================================================================
#' Gibbs sampler — Bayesian probit first stage, no moderators
#' @keywords internal
gibbs_sampling_selection <- function(gdata, n_iter = 1000, burn_in = 500,
                                     control = NULL) {
  ctrl <- resolve_sampler_control(control, has_Z = FALSE)
  .tau_default_only(ctrl)

  X_list       <- gdata$X_list
  y_list       <- gdata$y_list
  w_list       <- gdata$w_list
  row_idx_list <- gdata$row_idx_list
  K            <- length(gdata$cov$Xcols)
  J0           <- gdata$cov$J0

  fs    <- gdata$first_stage
  X_fs  <- fs$X_fs
  d_vec <- as.numeric(fs$d)
  n_obs <- length(d_vec)
  p_fs  <- ncol(X_fs)

  a_sa <- ctrl$a_sigma_alpha_prior; b_sa <- ctrl$b_sigma_alpha_prior
  a_st <- ctrl$a_sigma_tau_prior;   b_st <- ctrl$b_sigma_tau_prior
  s2rp <- if (!is.null(ctrl$sigma2_rho_prior)) ctrl$sigma2_rho_prior else 10

  mu_delta_prior <- if (is.null(ctrl$mu_delta_prior)) rep(0, p_fs)
  else as.numeric(ctrl$mu_delta_prior)
  Sigma_delta_prior_inv <- if (is.null(ctrl$Sigma_delta_prior))
    diag(1 / 10, p_fs)
  else {
    sdp <- as.numeric(ctrl$Sigma_delta_prior)
    if (length(sdp) == 1) diag(1 / sdp, p_fs) else diag(1 / sdp)
  }

  # Precompute fixed quantities
  XfsXfs       <- crossprod(X_fs)
  A_delta_base <- XfsXfs + Sigma_delta_prior_inv
  pre          <- .precompute_unit_stats(X_list, w_list, NULL, K, J0)
  XtWX         <- pre$XtWX
  N_total      <- sum(sapply(w_list, function(w) sum(w > 0)))   # rows with positive weight
  treat_idx    <- which(d_vec == 1L)
  ctrl_idx     <- which(d_vec == 0L)

  # Precompute per-unit weight sums for rho update
  w_unit_sums <- sapply(w_list, sum)

  beta_bd <- numeric(K * J0)
  rho     <- 0
  delta   <- if (!is.null(fs$delta0)) as.numeric(fs$delta0) else rep(0, p_fs)
  sigma2  <- 1
  tau     <- rep(1, K)
  z_star  <- ifelse(d_vec == 1, 0.5, -0.5)

  n_save         <- n_iter - burn_in
  beta_samples   <- matrix(0, n_save, K * J0)
  rho_samples    <- numeric(n_save)
  delta_samples  <- matrix(0, n_save, p_fs)
  sigma2_samples <- numeric(n_save)
  tau_samples    <- matrix(0, n_save, K)

  pb <- utils::txtProgressBar(min = 0, max = n_iter, style = 3)

  for (iter in seq_len(n_iter)) {

    # BLOCK 1: z*
    eta    <- as.numeric(X_fs %*% delta)
    z_star <- .sample_z_star(eta, d_vec, treat_idx, ctrl_idx)

    # BLOCK 2: delta
    b_delta     <- as.numeric(crossprod(X_fs, z_star)) +
      as.numeric(Sigma_delta_prior_inv %*% mu_delta_prior)
    cA_d        <- chol(A_delta_base)
    A_delta_inv <- chol2inv(cA_d)
    delta <- rMVNormCovariance(1,
                               mu    = as.numeric(A_delta_inv %*% b_delta),
                               Sigma = A_delta_inv)

    # BLOCK 3: nu_hat — split by unit using row_idx_list (no stacking)
    nu_hat   <- z_star - as.numeric(X_fs %*% delta)
    nu_list  <- lapply(row_idx_list, function(idx) nu_hat[idx])

    # BLOCK 4a: beta — y_tilde_j = y_j - rho * nu_j
    y_tilde_list <- lapply(seq_len(J0), function(j)
      y_list[[j]] - rho * nu_list[[j]])
    XtWy <- .compute_XtWy_units(X_list, w_list, y_tilde_list, K, J0)
    beta_bd <- .sample_beta_units(XtWX, XtWy, tau, sigma2, K, J0)

    # BLOCK 4b: rho (scalar)
    # nuWnu = sum_j sum_i w_ij * nu_ij^2
    # nuWy2 = sum_j sum_i w_ij * nu_ij * (y_ij - x_ij' beta_j)
    nuWnu <- 0; nuWy2 <- 0
    for (j in seq_len(J0)) {
      bj   <- beta_bd[((j-1L)*K+1L):(j*K)]
      Xj   <- X_list[[j]]
      r2j  <- y_list[[j]] - if (K==1L) as.numeric(Xj)*bj
      else as.numeric(Xj %*% bj)
      wj   <- w_list[[j]]
      nuj  <- nu_list[[j]]
      nuWnu <- nuWnu + sum(wj * nuj^2)
      nuWy2 <- nuWy2 + sum(wj * nuj * r2j)
    }
    v_rho <- 1 / (nuWnu / sigma2 + 1 / s2rp)
    rho   <- stats::rnorm(1, mean = v_rho * nuWy2 / sigma2, sd = sqrt(v_rho))

    # BLOCK 5: sigma2
    wss    <- .compute_wss(X_list, w_list, y_list, beta_bd, K, J0,
                           nu_list = nu_list, rho = rho)
    sigma2 <- 1 / stats::rgamma(1, shape = a_sa + N_total / 2,
                                rate  = b_sa + wss / 2)

    # BLOCK 6: tau
    bmat <- matrix(beta_bd, ncol = K, byrow = TRUE)
    for (k in seq_len(K))
      tau[k] <- sqrt(1 / stats::rgamma(1,
                                       shape = a_st + J0 / 2,
                                       rate  = b_st + sum(bmat[, k]^2) / 2))

    if (iter > burn_in) {
      s <- iter - burn_in
      beta_samples[s, ]  <- beta_bd
      rho_samples[s]     <- rho
      delta_samples[s, ] <- as.numeric(delta)
      sigma2_samples[s]  <- sigma2
      tau_samples[s, ]   <- tau
    }
    utils::setTxtProgressBar(pb, iter)
  }
  close(pb)
  colnames(delta_samples) <- colnames(X_fs)
  colnames(tau_samples)   <- gdata$cov$Xcols

  list(beta_samples = beta_samples, rho_samples = rho_samples,
       delta_samples = delta_samples, sigma2_samples = sigma2_samples,
       tau_samples = tau_samples)
}


# =============================================================================
#' Gibbs sampler — Bayesian probit first stage + second-stage moderators
#' @keywords internal
gibbs_sampling_selection_moderators <- function(gdata, n_iter = 1000,
                                                burn_in = 500,
                                                control = NULL) {
  ctrl <- resolve_sampler_control(control, has_Z = TRUE)
  .tau_default_only(ctrl)

  X_list       <- gdata$X_list
  y_list       <- gdata$y_list
  w_list       <- gdata$w_list
  row_idx_list <- gdata$row_idx_list
  Z            <- gdata$Z_block
  K            <- length(gdata$cov$Xcols)
  J0           <- gdata$cov$J0
  G            <- ncol(Z)
  k_tr         <- gdata$cov$intX

  fs    <- gdata$first_stage
  X_fs  <- fs$X_fs
  d_vec <- as.numeric(fs$d)
  n_obs <- length(d_vec)
  p_fs  <- ncol(X_fs)

  a_sa <- ctrl$a_sigma_alpha_prior; b_sa <- ctrl$b_sigma_alpha_prior
  a_st <- ctrl$a_sigma_tau_prior;   b_st <- ctrl$b_sigma_tau_prior
  s2rp <- if (!is.null(ctrl$sigma2_rho_prior)) ctrl$sigma2_rho_prior else 10

  mu_gamma_prior <- if (is.null(ctrl$mu_gamma_prior)) rep(0, G)
  else as.numeric(ctrl$mu_gamma_prior)
  Sigma_gamma_prior_inv <- if (length(ctrl$Sigma_gamma_prior) == 1)
    diag(1 / ctrl$Sigma_gamma_prior, G)
  else diag(1 / as.numeric(ctrl$Sigma_gamma_prior), G)

  mu_delta_prior <- if (is.null(ctrl$mu_delta_prior)) rep(0, p_fs)
  else as.numeric(ctrl$mu_delta_prior)
  Sigma_delta_prior_inv <- if (is.null(ctrl$Sigma_delta_prior))
    diag(1 / 10, p_fs)
  else {
    sdp <- as.numeric(ctrl$Sigma_delta_prior)
    if (length(sdp) == 1) diag(1 / sdp, p_fs) else diag(1 / sdp)
  }

  XfsXfs       <- crossprod(X_fs)
  A_delta_base <- XfsXfs + Sigma_delta_prior_inv
  pre          <- .precompute_unit_stats(X_list, w_list, NULL, K, J0)
  XtWX         <- pre$XtWX
  N_total      <- sum(sapply(w_list, function(w) sum(w > 0)))   # rows with positive weight
  treat_idx    <- which(d_vec == 1L)
  ctrl_idx     <- which(d_vec == 0L)

  beta_bd <- numeric(K * J0)
  gamma   <- rep(0, G)
  rho     <- 0
  delta   <- if (!is.null(fs$delta0)) as.numeric(fs$delta0) else rep(0, p_fs)
  sigma2  <- 1
  tau     <- rep(1, K)
  z_star  <- ifelse(d_vec == 1, 0.5, -0.5)

  n_save         <- n_iter - burn_in
  beta_samples   <- matrix(0, n_save, K * J0)
  gamma_samples  <- matrix(0, n_save, G)
  rho_samples    <- numeric(n_save)
  delta_samples  <- matrix(0, n_save, p_fs)
  sigma2_samples <- numeric(n_save)
  tau_samples    <- matrix(0, n_save, K)

  pb <- utils::txtProgressBar(min = 0, max = n_iter, style = 3)

  for (iter in seq_len(n_iter)) {

    # BLOCK 1: z*
    eta    <- as.numeric(X_fs %*% delta)
    z_star <- .sample_z_star(eta, d_vec, treat_idx, ctrl_idx)

    # BLOCK 2: delta
    b_delta     <- as.numeric(crossprod(X_fs, z_star)) +
      as.numeric(Sigma_delta_prior_inv %*% mu_delta_prior)
    cA_d        <- chol(A_delta_base)
    A_delta_inv <- chol2inv(cA_d)
    delta <- rMVNormCovariance(1,
                               mu    = as.numeric(A_delta_inv %*% b_delta),
                               Sigma = A_delta_inv)

    # BLOCK 3: nu_hat split by unit
    nu_hat  <- z_star - as.numeric(X_fs %*% delta)
    nu_list <- lapply(row_idx_list, function(idx) nu_hat[idx])

    # BLOCK 4a: beta with moderator prior mean + rho partial-out
    z_gamma  <- as.numeric(Z %*% gamma)
    pm_list  <- lapply(seq_len(J0), function(j) {
      pm <- rep(0, K); pm[k_tr] <- z_gamma[j]; pm
    })
    y_tilde_list <- lapply(seq_len(J0), function(j)
      y_list[[j]] - rho * nu_list[[j]])
    XtWy    <- .compute_XtWy_units(X_list, w_list, y_tilde_list, K, J0)
    beta_bd <- .sample_beta_units(XtWX, XtWy, tau, sigma2, K, J0,
                                  prior_mean = pm_list)

    # BLOCK 4b: gamma
    bmat    <- matrix(beta_bd, ncol = K, byrow = TRUE)
    beta_tr <- bmat[, k_tr]
    V_gamma <- solve(crossprod(Z) / tau[k_tr]^2 + Sigma_gamma_prior_inv)
    rhs     <- as.numeric(crossprod(Z, beta_tr)) / tau[k_tr]^2 +
      as.numeric(Sigma_gamma_prior_inv %*% mu_gamma_prior)
    gamma   <- rMVNormCovariance(1, mu = as.numeric(V_gamma %*% rhs),
                                 Sigma = V_gamma)

    # BLOCK 4c: rho (scalar)
    nuWnu <- 0; nuWy2 <- 0
    z_gamma2 <- as.numeric(Z %*% gamma)
    for (j in seq_len(J0)) {
      bj   <- beta_bd[((j-1L)*K+1L):(j*K)]
      Xj   <- X_list[[j]]
      r2j  <- y_list[[j]] - if (K==1L) as.numeric(Xj)*bj
      else as.numeric(Xj %*% bj)
      wj   <- w_list[[j]]
      nuj  <- nu_list[[j]]
      nuWnu <- nuWnu + sum(wj * nuj^2)
      nuWy2 <- nuWy2 + sum(wj * nuj * r2j)
    }
    v_rho <- 1 / (nuWnu / sigma2 + 1 / s2rp)
    rho   <- stats::rnorm(1, mean = v_rho * nuWy2 / sigma2, sd = sqrt(v_rho))

    # BLOCK 5: sigma2
    wss    <- .compute_wss(X_list, w_list, y_list, beta_bd, K, J0,
                           nu_list = nu_list, rho = rho)
    sigma2 <- 1 / stats::rgamma(1, shape = a_sa + N_total / 2,
                                rate  = b_sa + wss / 2)

    # BLOCK 6: tau — moderator-adjusted for treatment covariate
    z_gamma3 <- as.numeric(Z %*% gamma)
    for (k in seq_len(K)) {
      centered <- bmat[, k] - if (k == k_tr) z_gamma3 else 0
      tau[k]   <- sqrt(1 / stats::rgamma(1,
                                         shape = a_st + J0 / 2,
                                         rate  = b_st + sum(centered^2) / 2))
    }

    if (iter > burn_in) {
      s <- iter - burn_in
      beta_samples[s, ]  <- beta_bd
      gamma_samples[s, ] <- as.numeric(gamma)
      rho_samples[s]     <- rho
      delta_samples[s, ] <- as.numeric(delta)
      sigma2_samples[s]  <- sigma2
      tau_samples[s, ]   <- tau
    }
    utils::setTxtProgressBar(pb, iter)
  }
  close(pb)
  colnames(gamma_samples) <- colnames(Z)
  colnames(delta_samples) <- colnames(X_fs)
  colnames(tau_samples)   <- gdata$cov$Xcols

  list(beta_samples = beta_samples, gamma_samples = gamma_samples,
       rho_samples = rho_samples, delta_samples = delta_samples,
       sigma2_samples = sigma2_samples, tau_samples = tau_samples)
}


# =============================================================================
#  Standalone Gibbs utilities (unchanged from original)
# =============================================================================

#' Gibbs draw for binomial probit with sigma^2
#'
#' Performs one Gibbs sampling iteration for a binomial probit model with
#' latent variable augmentation (Albert and Chib 1993), including an update
#' for the variance parameter \eqn{\sigma^2}.
#'
#' @param X         Matrix of predictors \eqn{\lbrack n \times p \rbrack}.
#' @param y         Binary response vector (0/1) of length \eqn{n}.
#' @param beta      Current regression coefficients, length \eqn{p}.
#' @param Sigma_prior Prior covariance matrix \eqn{\lbrack p \times p \rbrack}
#'   for \eqn{\beta}.
#' @param mu_prior  Prior mean vector, length \eqn{p}.
#' @param sigma2    Current value of \eqn{\sigma^2}. Default 1.
#' @param alpha_0   Shape parameter of the Inv-Gamma prior on \eqn{\sigma^2}.
#'   Default 2.
#' @param beta_0    Rate parameter of the Inv-Gamma prior on \eqn{\sigma^2}.
#'   Default 2.
#'
#' @return A list with elements \code{beta}, \code{sigma2}, and \code{z}.
#' @importFrom truncnorm rtruncnorm
#' @export
gibbs_binomial_probit <- function(X, y, beta, Sigma_prior,
                                  mu_prior, sigma2 = 1,
                                  alpha_0 = 2, beta_0 = 2) {
  n <- length(y); p <- ncol(X)
  z <- rep(0, n)
  for (i in seq_len(n)) {
    mu_i <- X[i, ] %*% beta
    z[i] <- if (y[i] == 1)
      truncnorm::rtruncnorm(1, a = 0,   mean = mu_i, sd = sqrt(sigma2))
    else
      truncnorm::rtruncnorm(1, b = 0,   mean = mu_i, sd = sqrt(sigma2))
  }
  Sp_inv <- solve(Sigma_prior)
  Sp     <- solve(t(X) %*% X / sigma2 + Sp_inv)
  mp     <- Sp %*% (t(X) %*% z / sigma2 + Sp_inv %*% mu_prior)
  bn     <- MASS::mvrnorm(1, mp, Sp)
  as_    <- alpha_0 + n / 2
  bs_    <- beta_0 + 0.5 * sum((z - X %*% bn)^2)
  list(beta = bn, sigma2 = 1 / stats::rgamma(1, shape = as_, rate = bs_), z = z)
}

#' Single Gibbs draw for OLS model
#'
#' Performs one iteration of a Gibbs sampler for a simple OLS regression
#' model under a flat prior on \eqn{\beta} and an improper Jeffreys prior
#' on \eqn{\sigma^2}.
#'
#' @param y      Response vector \eqn{\lbrack n \times 1 \rbrack}.
#' @param X      Design matrix \eqn{\lbrack n \times p \rbrack}, including intercept.
#' @param beta   Current coefficient vector, length \eqn{p}.
#' @param sigma2 Current error variance.
#'
#' @return A list with elements \code{betaZ}, \code{sigmaZ2},
#'   and \code{residuals}.
#' @importFrom MASS mvrnorm
#' @export
gibbs_sampler_one_draw <- function(y, X, beta, sigma2) {
  n <- nrow(X)
  XtX_inv <- solve(t(X) %*% X)
  bs  <- MASS::mvrnorm(1, XtX_inv %*% t(X) %*% y, sigma2 * XtX_inv)
  res <- y - X %*% bs
  list(betaZ = bs,
       sigmaZ2 = 1 / stats::rgamma(1, shape = n/2, rate = sum(res^2)/2),
       residuals = res)
}

#' Gibbs draw for multivariate regression with covariance option
#'
#' Performs a single Gibbs sampling draw for a multivariate regression model.
#' Each outcome has its own predictor matrix. Supports diagonal (independent)
#' or dense (correlated) residual covariance structures.
#'
#' @param y_list         List of outcome vectors, one per dependent variable.
#' @param X_list         List of predictor matrices, one per outcome.
#' @param sigma_param    For \code{"diagonal"}: list of initial
#'   \eqn{\sigma^2_j} values. For \code{"dense"}: initial covariance
#'   matrix \eqn{\Sigma}.
#' @param covariance_type \code{"diagonal"} (default) or \code{"dense"}.
#'
#' @return A list with elements \code{beta_samples}, \code{sigma2_samples},
#'   \code{residuals}, \code{predicted}, and \code{covariance}.
#' @export
gibbs_sampler_one_draw_cov <- function(y_list, X_list, sigma_param,
                                       covariance_type = "diagonal") {
  p <- length(y_list); n <- nrow(X_list[[1]])
  beta_samples <- vector("list", p)
  resid_mat <- pred_mat <- matrix(0, n, p)
  sigma2_list <- if (covariance_type == "diagonal") sigma_param else NULL
  Sigma_inv   <- if (covariance_type == "dense") solve(sigma_param) else NULL
  for (j in seq_len(p)) {
    Xj <- X_list[[j]]; yj <- y_list[[j]]
    Ai <- solve(t(Xj) %*% Xj)
    bv <- if (covariance_type == "diagonal") sigma2_list[[j]] * Ai
    else Sigma_inv[j,j] * Ai
    beta_samples[[j]] <- MASS::mvrnorm(1, Ai %*% t(Xj) %*% yj, bv)
    rj <- yj - Xj %*% beta_samples[[j]]
    resid_mat[,j] <- rj; pred_mat[,j] <- Xj %*% beta_samples[[j]]
    if (covariance_type == "diagonal")
      sigma2_list[j] <- 1 / stats::rgamma(1, shape=n/2, rate=sum(rj^2)/2)
  }
  ss <- if (covariance_type == "dense") {
    MCMCpack::riwish(n + p + 1, t(resid_mat) %*% resid_mat)
  } else sigma2_list
  list(beta_samples = beta_samples, sigma2_samples = ss,
       residuals = as.data.frame(resid_mat),
       predicted = as.data.frame(pred_mat),
       covariance = if (covariance_type == "dense") ss else NULL)
}

utils::globalVariables(c("estimate","term","lower","upper","sig",".grp"))
