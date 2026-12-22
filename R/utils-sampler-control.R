#' Resolve sampler control parameters
#'
#' Internal helper that merges user-supplied sampler controls with defaults.
#'
#' @param control Optional named list of control parameters.
#' @param has_Z Logical; whether a second-stage moderator model is present.
#'
#' @return A named list of resolved control parameters.
#' @keywords internal
resolve_sampler_control <- function(control = NULL, has_Z = FALSE) {

  defaults <- list(
    # gamma prior (only used when Z_block present): the prior variance (one number or one per
    # column of Z), or "scaled": the square of gamma_scale times the data's scale for the treatment
    # coefficient (see .tau_auto_scale()), so that it means the same whatever the outcome's units
    Sigma_gamma_prior = 10,
    mu_gamma_prior = NULL,
    gamma_scale = 10,

    # sigma^2 prior
    a_sigma_alpha_prior = 2,
    b_sigma_alpha_prior = 2,

    # tau prior
    a_sigma_tau_prior = 2,
    b_sigma_tau_prior = 2,

    # how the moderator sampler draws gamma: "marginal" (unit coefficients integrated out)
    # or "conditional" (given the unit coefficients, the scheme up to 0.4.9)
    gamma_draw = "marginal",

    # prior on the dispersions tau: "inverse-gamma" on tau^2 (a_sigma_tau_prior, b_sigma_tau_prior;
    # in the outcome's own units) or "half-cauchy" on tau with a scale per unit-level coefficient
    tau_prior = "inverse-gamma",
    # half-Cauchy scales (length 1 or K); NULL = taken from the data, see .tau_auto_scale()
    tau_scale = NULL,
    # how tau is drawn: "conditional" (given the unit coefficients, the scheme up to 0.4.10) or
    # "marginal" (the coefficient whose dispersion it is integrated out, then drawn again given
    # the new tau); NULL = "conditional" with the inverse-gamma prior, "marginal" with half-Cauchy
    tau_draw = NULL
  )

  if (is.null(control)) return(.check_tau_control(defaults))

  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown) > 0) {
    stop(
      sprintf(
        "Unknown control parameter(s): %s",
        paste(unknown, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  out <- utils::modifyList(defaults, control)
  if (!is.character(out$gamma_draw) || length(out$gamma_draw) != 1L ||
      !out$gamma_draw %in% c("marginal", "conditional")) {
    stop("control$gamma_draw must be \"marginal\" or \"conditional\".", call. = FALSE)
  }
  .check_tau_control(out)
}

# The prior on tau and the way it is drawn: checked, and the way of drawing filled in.
.check_tau_control <- function(out) {
  sg <- out$Sigma_gamma_prior
  if (is.character(sg)) {
    if (length(sg) != 1L || sg != "scaled")
      stop("control$Sigma_gamma_prior must be positive numbers (variances) or \"scaled\".", call. = FALSE)
  } else if (!is.numeric(sg) || !length(sg) || anyNA(sg) || any(sg <= 0)) {
    stop("control$Sigma_gamma_prior must be positive numbers (variances) or \"scaled\".", call. = FALSE)
  }
  if (!is.numeric(out$gamma_scale) || length(out$gamma_scale) != 1L || !is.finite(out$gamma_scale) || out$gamma_scale <= 0)
    stop("control$gamma_scale must be one positive number.", call. = FALSE)
  for (nm in c("a_sigma_alpha_prior", "b_sigma_alpha_prior")) {
    v <- out[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0)
      stop(sprintf("control$%s must be one number, 0 or more.", nm), call. = FALSE)
  }
  if (!is.character(out$tau_prior) || length(out$tau_prior) != 1L ||
      !out$tau_prior %in% c("inverse-gamma", "half-cauchy")) {
    stop("control$tau_prior must be \"inverse-gamma\" or \"half-cauchy\".", call. = FALSE)
  }
  if (is.null(out$tau_draw)) {
    out$tau_draw <- if (out$tau_prior == "half-cauchy") "marginal" else "conditional"
  }
  if (!is.character(out$tau_draw) || length(out$tau_draw) != 1L ||
      !out$tau_draw %in% c("marginal", "conditional")) {
    stop("control$tau_draw must be \"marginal\" or \"conditional\".", call. = FALSE)
  }
  if (out$tau_prior == "half-cauchy" && out$tau_draw == "conditional") {
    stop("control$tau_prior = \"half-cauchy\" needs control$tau_draw = \"marginal\": ",
         "the conditional draw of tau is for the inverse-gamma prior only.", call. = FALSE)
  }
  if (!is.null(out$tau_scale)) {
    if (!is.numeric(out$tau_scale) || anyNA(out$tau_scale) || any(!is.finite(out$tau_scale)) ||
        any(out$tau_scale <= 0)) {
      stop("control$tau_scale must be positive numbers (one, or one per unit-level coefficient).",
           call. = FALSE)
    }
    if (out$tau_prior != "half-cauchy") {
      stop("control$tau_scale is the scale of the half-Cauchy prior: set control$tau_prior = ",
           "\"half-cauchy\" with it.", call. = FALSE)
    }
  }
  out
}
