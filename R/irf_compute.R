#' Compute structural impulse responses for a single draw
#'
#' Computes the structural impulse responses at horizons `0, ..., H` for the
#' given impact matrix and reduced-form coefficient matrix, through the VMA
#' recursion on the `n x n` lag matrices.
#'
#' @param impact The `n x n` impact matrix; columns index shocks.
#' @param B_rf Reduced-form coefficient matrix as returned by [recover_rf()].
#' @param n,p Number of variables and VAR lag order. Optional: by default
#'   they are read from the dimensions of `impact` and `B_rf`; if given, they
#'   must match them.
#' @param H Maximum impulse-response horizon.
#'
#' @return A three-dimensional array of dimension `n x (H + 1) x n`, indexed
#'   by `[variable, horizon, shock]`.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 120, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 50L)
#' S    <- rbind(c(1, -1, 0), c(1, 1, 0), c(-1, -1, 1))
#' acc  <- sign_restrict(post, S, max_tries = 500L, verbose = FALSE)
#'
#' irf1 <- compute_irf(acc[[1]]$impact, acc[[1]]$B_rf, H = 8L)
#' dim(irf1)                   # variable x horizon (0..H) x shock
#' irf1[1, , 3]                # response of variable 1 to shock 3 over horizons
#' @export
compute_irf <- function(impact, B_rf, n = NULL, p = NULL, H) {
    if (!is.matrix(impact) || nrow(impact) != ncol(impact))
        stop("`impact` must be a square n x n matrix.", call. = FALSE)
    if (is.null(n)) n <- nrow(impact)
    if (!all(dim(impact) == c(n, n)))
        stop("`impact` must be an n x n matrix with n = ", n, ".", call. = FALSE)
    if (is.null(p) && is.matrix(B_rf)) p <- (ncol(B_rf) - 1) / n
    if (!is.matrix(B_rf) || nrow(B_rf) != n || p < 1 || p != round(p) || ncol(B_rf) != 1 + n * p)
        stop("`B_rf` must be an n x (1 + n * p) matrix (intercept first); got ",
             nrow(B_rf), " x ", ncol(B_rf), ".", call. = FALSE)
    check_count(H, "H", min = 0L)

    # VMA recursion on the n x n lag matrices: Phi_0 = I,
    # Phi_h = sum_{j=1}^{min(h,p)} Phi_{h-j} B_j. Same numbers as powering the
    # companion matrix, at a fraction of the cost when n * p is large.
    B   <- B_rf[, -1, drop = FALSE]
    Phi <- vector("list", H + 1)
    Phi[[1]] <- diag(n)
    for (h in seq_len(H)) {
        acc <- matrix(0, n, n)
        for (j in seq_len(min(h, p))) {
            acc <- acc + Phi[[h - j + 1]] %*% B[, ((j - 1) * n + 1):(j * n), drop = FALSE]
        }
        Phi[[h + 1]] <- acc
    }

    irf <- array(0, dim = c(n, H + 1, n))
    for (h in 0:H) irf[, h + 1, ] <- Phi[[h + 1]] %*% impact
    irf
}


#' Collect impulse responses across accepted draws
#'
#' Loops [compute_irf()] over the list of accepted rotations returned by
#' [sign_restrict()] and stacks the resulting impulse-response arrays along a
#' fourth dimension indexing the draw.
#'
#' @param accepted The list of accepted draws returned by [sign_restrict()].
#' @param n,p Optional, as in [compute_irf()]: by default they are read from
#'   the draws in `accepted`; if given, they must match them.
#' @param H Maximum impulse-response horizon.
#' @param cumulative Which responses to cumulate over the horizons, draw by
#'   draw: `FALSE` (default) none, `TRUE` all variables, or the names or
#'   indices of some variables. Use it for variables that enter the VAR in
#'   differences or growth rates: the cumulated response at horizon `h` is
#'   the sum of the responses from `0` to `h`, that is the response of the
#'   level. Variables in levels should not be cumulated.
#'
#' @return An object of class `"acpbvar_irf"`: a four-dimensional array of
#'   dimension `n x (H + 1) x n x n_accepted` (variable x horizon x shock x
#'   draw), with variable and shock names as dimnames, and `print`,
#'   `summary` and `plot` methods. Subsetting with `[` returns a plain array.
#'   The attribute `"cumulative"` holds the names of the cumulated
#'   variables (empty if none).
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 120, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 200L)
#' S    <- rbind(c(1, -1, 0), c(1, 1, 0), c(-1, -1, 1))
#' acc  <- sign_restrict(post, S, max_tries = 500L, verbose = FALSE)
#'
#' irfs <- collect_irfs(acc, H = 8L)
#' dim(irfs)                   # variable x horizon x shock x accepted draw
#'
#' # Posterior median and 68% band of variable 1 to shock 3, horizons 0..8
#' apply(irfs[1, , 3, ], 1, quantile, probs = c(0.16, 0.5, 0.84))
#'
#' # if output and inflation were in differences: responses of their levels
#' irfs_c <- collect_irfs(acc, H = 8L, cumulative = c(1, 2))
#' @export
collect_irfs <- function(accepted, n = NULL, p = NULL, H, cumulative = FALSE) {

    check_accepted(accepted)
    if (is.null(n)) n <- nrow(accepted[[1]]$impact)
    if (is.null(p)) p <- (ncol(accepted[[1]]$B_rf) - 1) / n
    check_count(n, "n", min = 1L)
    if (!is.numeric(p) || length(p) != 1 || p < 1 || p != round(p))
        stop("`p` = ", p, " does not match the lag structure in `accepted`.", call. = FALSE)
    check_count(H, "H", min = 0L)
    if (!all(dim(accepted[[1]]$impact) == c(n, n)))
        stop("`n` = ", n, " does not match the ", nrow(accepted[[1]]$impact),
             " x ", ncol(accepted[[1]]$impact), " impact matrices in `accepted`.", call. = FALSE)
    if (ncol(accepted[[1]]$B_rf) != 1 + n * p)
        stop("`p` = ", p, " does not match the lag structure in `accepted` (B_rf has ",
             ncol(accepted[[1]]$B_rf), " columns, expected 1 + n * p = ", 1 + n * p, ").", call. = FALSE)
    # Returns: array n x (H+1) x n x n_accepted

    # names travel with the object: variables from post_sim(), shocks from the rows of S
    var_names   <- attr(accepted, "var_names")
    shock_names <- attr(accepted, "shock_names")
    if (is.null(var_names))   var_names   <- paste0("Var ", seq_len(n))
    if (is.null(shock_names)) shock_names <- character(0)
    if (length(shock_names) < n)       # partially identified: unnamed rotations after the identified ones
        shock_names <- c(shock_names, paste0("Shock ", seq(length(shock_names) + 1L, n)))

    # variables to cumulate, as indices
    if (is.logical(cumulative)) {
        if (length(cumulative) != 1 || is.na(cumulative))
            stop("`cumulative` must be TRUE, FALSE, or the names or indices of variables.", call. = FALSE)
        idx <- if (cumulative) seq_len(n) else integer(0)
    } else {
        idx <- unique(resolve_index(cumulative, var_names, "cumulative"))
    }

    n_acc <- length(accepted)
    irfs  <- array(NA, dim = c(n, H + 1, n, n_acc))

    for (a in seq_len(n_acc)) {
        irfs[, , , a] <- compute_irf(
            accepted[[a]]$impact,
            accepted[[a]]$B_rf,
            n, p, H
        )
    }

    # cumulate over horizons, draw by draw: slice h becomes the sum of slices 0..h
    if (length(idx) > 0 && H > 0) {
        for (h in 2:(H + 1)) {
            irfs[idx, h, , ] <- irfs[idx, h - 1, , , drop = FALSE] + irfs[idx, h, , , drop = FALSE]
        }
    }

    dimnames(irfs) <- list(var_names, paste0("h", 0:H), shock_names, NULL)
    class(irfs) <- "acpbvar_irf"
    attr(irfs, "cumulative") <- var_names[idx]
    irfs
}
