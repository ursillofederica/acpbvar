#' Hyperparameters of a fitted model
#'
#' Extracts the Empirical Bayes hyperparameters used by [post_sim()]: the
#' prior tightness of the own lags (`kappa1`) and of the other variables'
#' lags (`kappa2`), the maximised log marginal likelihood and the optimiser's
#' status, with the fixed settings of the prior.
#'
#' @param object An object returned by [post_sim()].
#' @param ... Not used.
#'
#' @return An object of class `"acpbvar_hyper"`, the same class returned by
#'   [optim_hyper()]: a list with `kappa1`, `kappa2`, `log_ml`, `convergence`,
#'   `elicit`, `kappa3` and `unit_root_mean`. `print()` and `summary()`
#'   display it.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 120, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 50L, verbose = FALSE)
#' h <- hyper(post)
#' h
#' h$kappa1
#' @export
hyper <- function(object, ...) UseMethod("hyper")

#' @rdname hyper
#' @export
hyper.acpbvar_post <- function(object, ...) {
    sp <- object$spec
    structure(list(
        kappa1  = unname(sp$kappa["kappa1"]),
        kappa2  = unname(sp$kappa["kappa2"]),
        log_ml  = sp$log_ml,
        convergence = sp$convergence,
        elicit  = sp$elicit,
        kappa3  = sp$kappa3,
        unit_root_mean = sp$unit_root_mean
    ), class = "acpbvar_hyper")
}

#' Impulse responses as a data frame
#'
#' Turns the array returned by [collect_irfs()] into a data frame in long
#' format, one row per variable, shock and horizon, with the posterior mean
#' and the requested quantiles; with `draws = TRUE`, one row per draw. The
#' result is ready for tables, for export, or for other graphics packages.
#'
#' @param x An object returned by [collect_irfs()].
#' @param row.names,optional Not used; present for consistency with the
#'   generic.
#' @param probs Quantile levels, in increasing order. Default
#'   `c(0.05, 0.16, 0.5, 0.84, 0.95)`: the median and the bounds of the 68%
#'   and 90% equal-tailed bands drawn by `plot()`.
#' @param vars,shocks Which variables and shocks to keep: integer indices or
#'   names. Default `NULL` keeps all.
#' @param draws Logical; if `TRUE`, return every draw (columns `draw` and
#'   `value`) instead of the posterior summaries. Default `FALSE`.
#' @param ... Not used.
#'
#' @return A data frame with columns `variable` and `shock` (factors, levels
#'   in the order of the model), `horizon` (integer, from 0), and either
#'   `mean` and one column per quantile, named `q5`, `q16`, `q50`, ... (the
#'   level in percent), or, with `draws = TRUE`, `draw` and `value`.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 120, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 200L, var_names = sim$var_names, verbose = FALSE)
#' S    <- rbind(supply = c(1, -1, 0), demand = c(1, 1, 0), monetary = c(-1, -1, 1))
#' acc  <- sign_restrict(post, S, max_tries = 500L, verbose = FALSE)
#' irfs <- collect_irfs(acc, H = 8L)
#'
#' df <- as.data.frame(irfs, shocks = "monetary")
#' head(df)
#' head(as.data.frame(irfs, draws = TRUE))
#' @export
as.data.frame.acpbvar_irf <- function(x, row.names = NULL, optional = FALSE,
                                      probs = c(0.05, 0.16, 0.5, 0.84, 0.95),
                                      vars = NULL, shocks = NULL, draws = FALSE, ...) {
    if (!is.numeric(probs) || length(probs) < 1 || any(probs < 0 | probs > 1) ||
        is.unsorted(probs, strictly = TRUE))
        stop("`probs` must be increasing quantile levels in [0, 1].", call. = FALSE)
    if (!is.logical(draws) || length(draws) != 1 || is.na(draws))
        stop("`draws` must be TRUE or FALSE.", call. = FALSE)
    d  <- dim(x); dn <- dimnames(x)
    var_names   <- if (!is.null(dn[[1]])) dn[[1]] else paste0("Var ", seq_len(d[1]))
    shock_names <- if (!is.null(dn[[3]])) dn[[3]] else paste0("Shock ", seq_len(d[3]))
    vars   <- resolve_index(vars,   var_names,   "vars")
    shocks <- resolve_index(shocks, shock_names, "shocks")
    a <- unclass(x)[vars, , shocks, , drop = FALSE]
    nv <- length(vars); H1 <- d[2]; ns <- length(shocks); R <- d[4]

    # first index fastest: variable, then horizon, then shock (then draw)
    key <- data.frame(
        variable = factor(rep(var_names[vars], times = H1 * ns), levels = var_names[vars]),
        shock    = factor(rep(shock_names[shocks], each = nv * H1), levels = shock_names[shocks]),
        horizon  = rep(rep(seq_len(H1) - 1L, each = nv), times = ns)
    )
    if (draws) {
        out <- key[rep(seq_len(nrow(key)), times = R), , drop = FALSE]
        out$draw  <- rep(seq_len(R), each = nrow(key))
        out$value <- as.vector(a)
    } else {
        flat <- matrix(a, ncol = R)                       # (variable x horizon x shock) x draw
        q <- t(apply(flat, 1, stats::quantile, probs = probs, names = FALSE))
        if (length(probs) == 1) q <- t(q)
        colnames(q) <- sprintf("q%g", 100 * probs)
        out <- cbind(key, mean = rowMeans(flat), q)
        out <- out[order(out$variable, out$shock, out$horizon), , drop = FALSE]
    }
    rownames(out) <- NULL
    out
}
