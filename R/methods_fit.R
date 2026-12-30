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

#' Posterior of the VAR coefficients as a data frame
#'
#' Returns the posterior of the VAR coefficients in long format, one row per
#' equation and regressor, with the posterior mean and the requested
#' quantiles; with `draws = TRUE`, one row per draw, so that any function of
#' the coefficients (a covariance, a sum of lag coefficients, a persistence
#' measure) can be computed from the draws.
#'
#' With `form = "reduced"` the coefficients are those of `B_rf`, as in
#' [coef()]. With `form = "structural"` they are those of the recursive
#' A-form, `A y_t = B x_t + e_t`, on which the prior is defined: the rows of
#' `A` give the contemporaneous coefficients (only the free elements, below
#' the diagonal; the diagonal is fixed at one and the upper triangle at
#' zero), the rows of `B` the intercepts and lag coefficients. As for
#' [coef()], the A-form does not deliver the shocks identified by
#' [sign_restrict()].
#'
#' @param x An object returned by [post_sim()].
#' @param row.names,optional Not used; present for consistency with the
#'   generic.
#' @param form `"reduced"` (default) or `"structural"`.
#' @param probs Quantile levels, in increasing order. Default
#'   `c(0.05, 0.16, 0.5, 0.84, 0.95)`.
#' @param draws Logical; if `TRUE`, return every draw (columns `draw` and
#'   `value`) instead of the posterior summaries. Default `FALSE`.
#' @param ... Not used.
#'
#' @return A data frame with columns `equation` (factor, levels in the order
#'   of the variables), `regressor` (factor, levels `const`, `<var>.l1`, ...
#'   as in [coef()]; with `form = "structural"`, preceded by the variable
#'   names for the contemporaneous coefficients), for `form = "structural"`
#'   also `matrix` (`"A"` or `"B"`), and either `mean` and one column per
#'   quantile, named `q5`, `q16`, `q50`, ... (the level in percent), or, with
#'   `draws = TRUE`, `draw` and `value`.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 150, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 200L, var_names = sim$var_names, verbose = FALSE)
#' head(as.data.frame(post))
#' st <- as.data.frame(post, form = "structural", probs = c(0.05, 0.95))
#' subset(st, matrix == "A")
#'
#' # posterior covariance of the coefficients of the first equation
#' d  <- as.data.frame(post, draws = TRUE)
#' d1 <- subset(d, equation == "output")
#' W  <- matrix(d1$value, ncol = nlevels(d1$regressor), byrow = TRUE,
#'              dimnames = list(NULL, levels(d1$regressor)))
#' round(cov(W), 4)
#' @export
as.data.frame.acpbvar_post <- function(x, row.names = NULL, optional = FALSE,
                                       form = c("reduced", "structural"),
                                       probs = c(0.05, 0.16, 0.5, 0.84, 0.95),
                                       draws = FALSE, ...) {
    check_post(x)
    form <- match.arg(form)
    if (!is.numeric(probs) || length(probs) < 1 || any(probs < 0 | probs > 1) ||
        is.unsorted(probs, strictly = TRUE))
        stop("`probs` must be increasing quantile levels in [0, 1].", call. = FALSE)
    if (!is.logical(draws) || length(draws) != 1 || is.na(draws))
        stop("`draws` must be TRUE or FALSE.", call. = FALSE)

    d  <- rf_draws(x)
    n  <- x$spec$n; R <- x$spec$R
    vn <- var_labels(x$spec$var_names, n)
    cn <- coef_colnames(vn, x$spec$p)
    k  <- length(cn)

    # flat: one row per coefficient, one column per draw; key: what each row is
    if (form == "reduced") {
        flat <- matrix(d$B_rf, ncol = R)                  # equation fastest, then regressor
        key  <- data.frame(
            equation  = factor(rep(vn, times = k), levels = vn),
            regressor = factor(rep(cn, each = n), levels = cn)
        )
    } else {
        free <- which(lower.tri(diag(n)))                 # free elements of A, column-major
        flat <- rbind(matrix(d$A, ncol = R)[free, , drop = FALSE],
                      matrix(d$B_struct, ncol = R))
        lev  <- c(vn, cn)
        key  <- data.frame(
            equation  = factor(c(vn[row(diag(n))[free]], rep(vn, times = k)), levels = vn),
            regressor = factor(c(vn[col(diag(n))[free]], rep(cn, each = n)), levels = lev),
            matrix    = c(rep("A", length(free)), rep("B", n * k))
        )
    }

    if (draws) {
        out <- key[rep(seq_len(nrow(key)), times = R), , drop = FALSE]
        out$draw  <- rep(seq_len(R), each = nrow(key))
        out$value <- as.vector(flat)
        out <- out[order(out$draw, out$equation, out$regressor), , drop = FALSE]
    } else {
        q <- t(apply(flat, 1, stats::quantile, probs = probs, names = FALSE))
        if (length(probs) == 1) q <- t(q)
        colnames(q) <- sprintf("q%g", 100 * probs)
        out <- cbind(key, mean = rowMeans(flat), q)
        out <- out[order(out$equation, out$regressor), , drop = FALSE]
    }
    rownames(out) <- NULL
    out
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
#' @return A `TT x n` matrix, one column per variable. If `Y` was a time
#'   series, a time series starting `p` periods after `Y`; if `Y` had row
#'   names (for example dates), the last `TT` of them as row names.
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
    add_time(Yhat, object)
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
    add_time(E, object)
}

# Dates of the last TT observations, from the input of post_sim(): a ts that
# starts p periods after Y, or the last TT row names (internal)
add_time <- function(M, object) {
    tm <- object$spec$time
    if (is.null(tm)) return(M)                      # fits made before 0.3.0
    if (!is.null(tm$tsp)) {
        return(stats::ts(M, start = tm$tsp[1] + object$spec$p / tm$tsp[3], frequency = tm$tsp[3]))
    }
    if (!is.null(tm$rownames)) rownames(M) <- utils::tail(tm$rownames, nrow(M))
    M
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

#' Plot the marginal likelihood around the Empirical Bayes hyperparameters
#'
#' Evaluates the log marginal likelihood of the model on a grid of
#' `(log kappa1, log kappa2)` centred on the Empirical Bayes estimates and
#' draws, relative to its value at the optimum, the contour plot of the
#' surface and the profile of each hyperparameter, that is the maximum over
#' the grid of the other hyperparameter. The plot shows whether the
#' optimiser reached the maximum and how flat the surface is around it;
#' tilted contours indicate that the two hyperparameters interact.
#'
#' @param x An object returned by [post_sim()].
#' @param y Not used.
#' @param n_grid Number of grid points per hyperparameter, an odd integer of at
#'   least 3, so that the optimum is the centre of the grid. Default `51`
#'   (`n_grid^2` evaluations of the marginal likelihood).
#' @param span Half-width of the grid on the log scale: the grid runs from
#'   `log(kappa) - span` to `log(kappa) + span`. Default `2`.
#' @param nlevels Number of contour levels. Default `12`.
#' @param col Colour of the contours and profiles. Default `"#1F3A5F"`.
#' @param col_opt Colour marking the optimum. Default `"#B23A48"`.
#' @param ... Further arguments passed to [graphics::contour()].
#'
#' @return Called for its side effect (three panels: contour plot, profile
#'   of `kappa1`, profile of `kappa2`). Invisibly, a list with `grid` (the
#'   values of `kappa1` and `kappa2`), `log_ml` (the `n_grid x n_grid` matrix of log
#'   marginal likelihoods, rows indexing `kappa1`), `relative` (the same
#'   minus the value at the optimum) and `profile` (the two relative
#'   profiles) and `at_edge` (for each hyperparameter, the grid points at
#'   which the maximum over the other hyperparameter lies on the edge of the
#'   grid, so that the profile there is only a lower bound; these stretches
#'   are drawn dashed, and widening `span` makes them exact). A warning is
#'   issued if a grid point exceeds the optimum found by the optimiser: since
#'   the grid is centred on the optimum, this also covers a profile whose
#'   maximum falls on the edge of the grid.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 150, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 50L, verbose = FALSE)
#' plot(post, n_grid = 21)
#' @export
plot.acpbvar_post <- function(x, y, n_grid = 51, span = 2, nlevels = 12,
                              col = "#1F3A5F", col_opt = "#B23A48", ...) {
    check_post(x)
    h  <- hyper(x)
    sp <- x$spec

    # convergence check: the plot is the diagnostic, so warn and go on
    if (h$convergence != 0)
        warning("The hyperparameter optimisation did not converge (code ", h$convergence,
                "): the plot shows where the optimiser stopped.", call. = FALSE)

    # dimension checks
    if (length(n_grid) != 1L || !is.numeric(n_grid) || !is.finite(n_grid) || n_grid < 3 || n_grid %% 2 != 1)
        stop("`n_grid` must be an odd integer greater than or equal to 3.", call. = FALSE)
    if (length(span) != 1L || !is.numeric(span) || !is.finite(span) || span <= 0)
        stop("`span` must be a positive number.", call. = FALSE)

    # parameter grids
    k1 <- exp(seq(log(h$kappa1) - span, log(h$kappa1) + span, length.out = n_grid))
    k2 <- exp(seq(log(h$kappa2) - span, log(h$kappa2) + span, length.out = n_grid))

    # Z[i, j] = log p(Y | kappa1_i, kappa2_j, kappa3)
    suff <- suff_stats(x$dat$y_list, x$dat$X_list)
    Z <- sapply(k2, function(b) {
        sapply(k1, function(a) {
            log_mlik_asym(x$dat$y_list, x$dat$X_list, sp$p, sp$s2,
                          a, b, sp$kappa3, sp$unit_root_mean, elicit = sp$elicit, suff = suff)
        })
    })
    if (any(!is.finite(Z)))
        stop("Non-finite log marginal likelihood values on the grid; try a smaller `span`.", call. = FALSE)

    # relative log marginal likelihood
    Z_rel <- Z - h$log_ml
    if (max(Z_rel) > 1e-5)
        warning("A grid point exceeds the optimum found by the optimiser by ",
                format(signif(max(Z_rel), 3)), ": the Empirical Bayes estimates may not be the maximum.",
                call. = FALSE)

    # profile log marginal likelihoods (maximum over the grid of the other hyperparameter)
    prof_k1 <- apply(Z_rel, 1, max)
    prof_k2 <- apply(Z_rel, 2, max)
    # points where the maximum over the other hyperparameter lies on the edge of
    # the grid: there the profile is only a lower bound (drawn dashed)
    edge1 <- apply(Z_rel, 1, which.max) %in% c(1L, n_grid)
    edge2 <- apply(Z_rel, 2, which.max) %in% c(1L, n_grid)

    # graphical parameters
    op <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(op))
    graphics::par(mfrow = c(1, 3), mar = c(4, 4.2, 2.4, 1), mgp = c(2.4, 0.6, 0))
    lk1 <- log(k1); lk2 <- log(k2)
    l1  <- log(h$kappa1); l2 <- log(h$kappa2)
    col_grid <- "grey92"
    frame <- function(xv, yv) {
        graphics::abline(v = pretty(xv), h = pretty(yv), col = col_grid)
        graphics::axis(1, col = NA, col.ticks = "grey60", cex.axis = 0.85, tcl = -0.25)
        graphics::axis(2, las = 1, col = NA, col.ticks = "grey60", cex.axis = 0.85, tcl = -0.25)
    }
    profile_line <- function(xv, yv, edge) {
        # solid where the profile is exact, dashed on segments touching a lower bound
        m <- length(xv)
        graphics::segments(xv[-m], yv[-m], xv[-1], yv[-1], lwd = 2.5, col = col,
                           lty = ifelse(edge[-m] | edge[-1], 2, 1), lend = 1)
        if (any(edge))
            graphics::mtext("dashed: lower bound", side = 3, line = 0.1, adj = 1,
                            cex = 0.65, col = "grey35")
    }

    # contour plot
    graphics::plot(NA, xlim = range(lk1), ylim = range(lk2), axes = FALSE,
                   xlab = expression(log(kappa[1])), ylab = expression(log(kappa[2])))
    frame(lk1, lk2)
    graphics::contour(lk1, lk2, Z_rel, nlevels = nlevels, col = col, lwd = 1.3,
                      labcex = 0.7, add = TRUE, ...)
    graphics::abline(v = l1, h = l2, col = "grey65", lty = 3)
    graphics::points(l1, l2, pch = 19, col = col_opt, cex = 1.4)
    graphics::title("Log marginal likelihood (relative)", adj = 0, font.main = 1, cex.main = 1)

    # profile of kappa1
    graphics::plot(NA, xlim = range(lk1), ylim = range(prof_k1, 0), axes = FALSE,
                   xlab = expression(log(kappa[1])), ylab = "Relative profile log ML")
    frame(lk1, prof_k1)
    graphics::abline(v = l1, col = col_opt, lty = 2)
    graphics::abline(h = 0, col = "grey40", lty = 3)
    profile_line(lk1, prof_k1, edge1)
    graphics::points(l1, 0, pch = 19, col = col_opt)
    graphics::title(expression("Profile of " * kappa[1]), adj = 0, font.main = 1, cex.main = 1)

    # profile of kappa2
    graphics::plot(NA, xlim = range(lk2), ylim = range(prof_k2, 0), axes = FALSE,
                   xlab = expression(log(kappa[2])), ylab = "Relative profile log ML")
    frame(lk2, prof_k2)
    graphics::abline(v = l2, col = col_opt, lty = 2)
    graphics::abline(h = 0, col = "grey40", lty = 3)
    profile_line(lk2, prof_k2, edge2)
    graphics::points(l2, 0, pch = 19, col = col_opt)
    graphics::title(expression("Profile of " * kappa[2]), adj = 0, font.main = 1, cex.main = 1)

    # return results
    invisible(list(
        grid     = list(kappa1 = k1, kappa2 = k2),
        log_ml   = Z,
        relative = Z_rel,
        profile  = list(kappa1 = prof_k1, kappa2 = prof_k2),
        at_edge  = list(kappa1 = edge1, kappa2 = edge2)
    ))
}
