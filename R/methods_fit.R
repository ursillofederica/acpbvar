# Methods on the fitted model: coef, fitted, residuals, plot (marginal
# likelihood profile).

# All posterior draws mapped to A, B_struct and B_rf through recover_rf(),
# stacked on the last dimension (internal)
rf_draws <- function(post) {
    check_post(post)
    n <- post$spec$n
    R <- post$spec$R
    k <- 1 + n * post$spec$p
    A        <- array(NA_real_, c(n, n, R))
    B_struct <- array(NA_real_, c(n, k, R))
    B_rf     <- array(NA_real_, c(n, k, R))
    for (r in seq_len(R)) {
        rf <- recover_rf(post$samples$theta[[r]], post$samples$sigma2[r, ])
        A[, , r]        <- rf$A
        B_struct[, , r] <- rf$B_struct
        B_rf[, , r]     <- rf$B_rf
    }
    return(list(A = A, B_rf = B_rf, B_struct = B_struct))
}

# names of the coefficient columns: const, then all variables at lag 1, lag 2, ... (internal)
coef_colnames <- function(vn, p) {
    n <- length(vn)
    c("const", paste0(rep(vn, times = p), ".l", rep(seq_len(p), each = n)))
}

#' Posterior estimates of the VAR coefficients
#'
#' Returns the posterior mean (or median) of the VAR coefficients, computed
#' element by element over the posterior draws, either in reduced form or in
#' the structural A-form on which the prior is defined.
#'
#' The reduced-form coefficients are `B_rf = A^{-1} (b, B_1, ..., B_p)`. As
#' this map is not linear, the estimate returned is the posterior mean (or
#' median) of `B_rf` over the draws, not `B_rf` evaluated at the posterior
#' mean of the structural coefficients.
#'
#' The structural form is the recursive A-form in the order of the columns of
#' `Y`: `A` is lower triangular with ones on the diagonal. It is the
#' parametrisation on which the asymmetric conjugate prior is elicited and
#' sampled; it does not deliver the shocks identified by [sign_restrict()],
#' which are rotations of the reduced form.
#'
#' @param object An object returned by [post_sim()].
#' @param stat `"mean"` (default) or `"median"`: the posterior summary taken
#'   over the draws.
#' @param form `"reduced"` (default) or `"structural"`.
#' @param ... Not used.
#'
#' @return With `form = "reduced"`, a matrix with `n` rows (equations, named
#'   after the variables) and `1 + n * p` columns: `const`, then the lags in
#'   the order `<var>.l1` for all variables, `<var>.l2`, and so on. With
#'   `form = "structural"`, a list with `A`, the `n x n` contemporaneous
#'   matrix, and `B`, the `n x (1 + n * p)` matrix of intercepts and lag
#'   coefficients of the A-form, with the same column names.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 150, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 200L, var_names = sim$var_names, verbose = FALSE)
#' coef(post)
#' coef(post, stat = "median")
#' coef(post, form = "structural")$A
#' @importFrom stats coef
#' @export
coef.acpbvar_post <- function(object, stat = c("mean", "median"),
                              form = c("reduced", "structural"), ...) {
    check_post(object)
    stat <- match.arg(stat)
    form <- match.arg(form)
    d    <- rf_draws(object)
    fun  <- if (stat == "mean") mean else stats::median

    vn <- var_labels(object$spec$var_names, object$spec$n)
    cn <- coef_colnames(vn, object$spec$p)

    if (form == "reduced") {
        B <- apply(d$B_rf, c(1, 2), fun)
        dimnames(B) <- list(vn, cn)
        return(B)
    }
    A <- apply(d$A, c(1, 2), fun)
    B <- apply(d$B_struct, c(1, 2), fun)
    dimnames(A) <- list(vn, vn)
    dimnames(B) <- list(vn, cn)
    list(A = A, B = B)
}

#' Fitted values and residuals of the VAR
#'
#' `fitted()` returns the fitted values of the reduced-form VAR,
#' `X B_rf'`; `residuals()` the reduced-form residuals `u_t = y_t - B_rf x_t`
#' or the structural residuals `e_t = A y_t - B x_t` of the recursive A-form.
#' With `stat = "mean"` they are evaluated at the posterior mean of the
#' coefficients, which equals their posterior mean because they are linear
#' in the coefficients; with `stat = "median"`, they are computed draw by
#' draw and the posterior median is taken element by element.
#'
#' The first `p` observations have no lags and are excluded: the result has
#' `TT = T - p` rows, matching the last `TT` rows of `Y`. The structural
#' residuals are those of the recursive A-form in the order of the columns of
#' `Y`, on which the prior is defined; they are not the shocks identified by
#' [sign_restrict()].
#'
#' @param object An object returned by [post_sim()].
#' @param stat `"mean"` (default) or `"median"`: the posterior summary taken
#'   over the draws.
#' @param form For `residuals()`: `"reduced"` (default) or `"structural"`.
#' @param ... Not used.
#'
#' @return A `TT x n` matrix, one column per variable.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 150, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 200L, var_names = sim$var_names, verbose = FALSE)
#' head(fitted(post))
#' u <- residuals(post)
#' e <- residuals(post, form = "structural")
#' round(cor(e), 2)            # close to diagonal
#' acf(u[, "output"])
#' @importFrom stats fitted residuals
#' @export
fitted.acpbvar_post <- function(object, stat = c("mean", "median"), ...) {
    check_post(object)
    stat <- match.arg(stat)

    X <- object$dat$X_list[[1]]
    n <- object$spec$n

    if (stat == "mean") {
        Yhat <- X %*% t(coef(object))
    } else {
        d <- rf_draws(object)
        R <- object$spec$R
        Yhat_draws <- array(NA_real_, c(nrow(X), n, R))
        for (r in seq_len(R)) {
            Yhat_draws[, , r] <- X %*% t(d$B_rf[, , r])
        }
        Yhat <- apply(Yhat_draws, c(1, 2), stats::median)
    }
    dimnames(Yhat) <- list(NULL, var_labels(object$spec$var_names, n))
    Yhat
}

#' @rdname fitted.acpbvar_post
#' @export
residuals.acpbvar_post <- function(object, stat = c("mean", "median"),
                                   form = c("reduced", "structural"), ...) {
    check_post(object)
    stat <- match.arg(stat)
    form <- match.arg(form)

    X     <- object$dat$X_list[[1]]
    Y_eff <- do.call(cbind, object$dat$y_list)

    if (stat == "mean") {
        if (form == "reduced") {
            E <- Y_eff - X %*% t(coef(object))
        } else {
            cf <- coef(object, form = "structural")
            E  <- Y_eff %*% t(cf$A) - X %*% t(cf$B)
        }
    } else {
        d <- rf_draws(object)
        R <- object$spec$R
        E_draws <- array(NA_real_, c(nrow(X), ncol(Y_eff), R))
        for (r in seq_len(R)) {
            if (form == "reduced") {
                E_draws[, , r] <- Y_eff - X %*% t(d$B_rf[, , r])
            } else {
                E_draws[, , r] <- Y_eff %*% t(d$A[, , r]) - X %*% t(d$B_struct[, , r])
            }
        }
        E <- apply(E_draws, c(1, 2), stats::median)
    }
    dimnames(E) <- list(NULL, var_labels(object$spec$var_names, object$spec$n))
    E
}

#' Number of observations used in the fit
#'
#' @param object An object returned by [post_sim()].
#' @param ... Not used.
#' @return The effective number of observations, `T - p`.
#' @examples
#' sim  <- simulate_var_example(n_obs = 150, seed = 1)
#' post <- post_sim(sim$Y, p = 2L, R = 50L, verbose = FALSE)
#' nobs(post)                  # 148
#' @importFrom stats nobs
#' @export
nobs.acpbvar_post <- function(object, ...) {
    check_post(object)
    object$spec$TT
}
