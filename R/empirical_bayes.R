#' Closed-form log marginal likelihood under the asymmetric Minnesota prior
#'
#' Returns the log marginal likelihood of the data under the asymmetric A-form
#' prior, exploiting Normal-Inverse-Gamma conjugacy equation by equation. The
#' computation reuses the Cholesky factor of the posterior precision matrix
#' to avoid forming explicit matrix inverses, and accumulates the per-equation
#' contributions into the joint log marginal likelihood.
#'
#' @inheritParams build_prior_asym
#' @param X_list Per-equation regressor matrices as produced by [build_yX()].
#'
#' @return Numeric scalar, the joint log marginal likelihood.
#'
#' @keywords internal
log_mlik_asym <- function(y_list, X_list, p, s2, kappa1, kappa2,
                          kappa3 = 100, unit_root_mean = FALSE,
                          elicit = c("structural", "reduced")) {

    elicit <- match.arg(elicit)
    prior <- build_prior_asym(y_list, p, s2, kappa1, kappa2, kappa3, unit_root_mean,
                              elicit = elicit)
    m_i   <- prior$m
    V_i   <- prior$V
    nu_i  <- prior$nu
    S_i   <- prior$S

    n       <- length(y_list)
    log_ml  <- 0

    for (i in seq_len(n)) {

        y  <- y_list[[i]]
        X  <- X_list[[i]]
        TT <- nrow(X)

        Vinv <- 1 / V_i[[i]]
        m    <- m_i[[i]]

        # K_theta = V^{-1} + X'X
        K  <- crossprod(X) + diag(Vinv)
        UK <- chol(K)

        q         <- Vinv * m + drop(crossprod(X, y))
        z         <- forwardsolve(t(UK), q)
        theta_hat <- backsolve(UK, z)

        yy         <- drop(crossprod(y))
        m_Vinv_m   <- sum(m * Vinv * m)
        correction <- drop(crossprod(theta_hat, K %*% theta_hat))
        S_hat      <- S_i[i] + 0.5 * (yy + m_Vinv_m - correction)

        nu_post <- nu_i[i] + TT / 2

        log_det_Vinv <- sum(log(Vinv))
        log_det_K    <- 2 * sum(log(diag(UK)))

        log_ml_i <- -0.5 * TT * log(2 * pi) +
                     0.5 * log_det_Vinv -
                     0.5 * log_det_K +
                     lgamma(nu_post) - lgamma(nu_i[i]) +
                     nu_i[i] * log(S_i[i]) - nu_post * log(S_hat)

        log_ml <- log_ml + log_ml_i
    }

    log_ml
}


#' Empirical Bayes selection of Minnesota prior tightness
#'
#' Selects the own-lag and cross-lag tightness parameters
#' \eqn{(\kappa_1, \kappa_2)} by maximising the closed-form log marginal
#' likelihood. Optimisation is performed by Nelder-Mead in log-space, with the
#' transformation `kappa = exp(log_kappa)` ensuring positivity. The marginal
#' likelihood is evaluated under the prior selected by `elicit`, so that the
#' tightness is optimised for the prior actually used in estimation.
#'
#' @inheritParams log_mlik_asym
#' @param init Numeric vector of length 2; starting values for
#'   `(kappa1, kappa2)`. Default `c(0.04, 0.004)`.
#'
#' @return An object of class `"acpbvar_hyper"` (a list, with `print` and
#'   `summary` methods) with `kappa1`, `kappa2`, the optimised `log_ml`, the
#'   `convergence` code returned by [stats::optim()], and the settings used
#'   (`elicit`, `kappa3`, `unit_root_mean`, `init`).
#'
#' @examples
#' sim <- simulate_var_example(n_obs = 120, seed = 1)
#' dat <- build_yX(sim$Y, p = 1L)
#' s2  <- build_s2(dat$y_list)$s2
#'
#' opt <- optim_hyper(dat$y_list, dat$X_list, p = 1L, s2 = s2)
#' opt$kappa1                  # own-lag tightness (larger = looser)
#' opt$kappa2                  # cross-lag tightness, usually much smaller
#' opt$convergence             # 0 means the optimiser converged
#' @export
optim_hyper <- function(y_list, X_list, p, s2,
                        kappa3 = 100, unit_root_mean = FALSE,
                        elicit = c("structural", "reduced"),
                        init = c(0.04, 0.004)) {

    elicit <- match.arg(elicit)
    check_lists(y_list, X_list, p)
    if (length(s2) != length(y_list) || !is.numeric(s2) || any(!is.finite(s2)) || any(s2 <= 0))
        stop("`s2` must be a vector of positive residual variances, one per equation ",
             "(", length(y_list), "), as returned by build_s2()$s2.", call. = FALSE)
    check_positive(kappa3, "kappa3")
    if (length(init) != 2 || !is.numeric(init) || any(init <= 0))
        stop("`init` must be two positive starting values c(kappa1, kappa2).", call. = FALSE)

    neg_log_ml <- function(log_kappa) {
        k1 <- exp(log_kappa[1])
        k2 <- exp(log_kappa[2])
        -log_mlik_asym(y_list, X_list, p, s2, k1, k2, kappa3, unit_root_mean,
                       elicit = elicit)
    }

    opt <- stats::optim(log(init), neg_log_ml, method = "Nelder-Mead",
                        control = list(maxit = 5000))

    structure(list(
        kappa1  = exp(opt$par[1]),
        kappa2  = exp(opt$par[2]),
        log_ml  = -opt$value,
        convergence = opt$convergence,
        elicit  = elicit,
        kappa3  = kappa3,
        unit_root_mean = unit_root_mean,
        init    = init
    ), class = "acpbvar_hyper")
}
