#' Build response and regressor matrices for the A-form VAR
#'
#' Constructs the equation-by-equation response vectors and regressor matrices
#' required by the asymmetric A-form representation of a structural VAR. For
#' equation `i`, the regressors include the lagged values of all variables, an
#' intercept, and (for `i > 1`) the contemporaneous values of variables `1`
#' through `i - 1` entered with a negative sign, so that the impact matrix is
#' lower triangular by construction.
#'
#' @param Y A `T x n` numeric matrix, data frame with numeric columns or
#'   multivariate time series of observations on the `n` endogenous
#'   variables, with rows ordered chronologically.
#' @param p The VAR lag order (positive integer).
#'
#' @return An object of class `"acpbvar_data"` (a list, with `print` and
#'   `summary` methods) with the following elements:
#'   \describe{
#'     \item{`y_list`}{A list of length `n`; `y_list[[i]]` is the post-lag
#'       response vector for equation `i`, of length `TT = T - p`.}
#'     \item{`X_list`}{A list of length `n`; `X_list[[i]]` is the regressor
#'       matrix for equation `i`, with `TT` rows and `(i - 1) + 1 + n * p`
#'       columns (contemporaneous block, intercept, lagged variables).}
#'     \item{`n`}{Number of endogenous variables.}
#'     \item{`p`}{VAR lag order.}
#'     \item{`TT`}{Effective sample size after lag truncation.}
#'     \item{`var_names`}{The column names of `Y`, or `NULL`.}
#'   }
#'
#' @examples
#' sim <- simulate_var_example(n_obs = 120, seed = 1)
#' dat <- build_yX(sim$Y, p = 1L)
#'
#' dat
#' summary(dat)                # regressors per equation: 4, 5, 6 (intercept +
#'                             # n*p lags, plus the contemporaneous variables
#'                             # ordered before the equation, with a minus sign)
#' @export
build_yX <- function(Y, p) {

    Y <- as_Y(Y, fun = "build_yX")$Y
    check_count(p, "p", min = 1L, max = nrow(Y) - 1L)

    T_full <- nrow(Y)
    n      <- ncol(Y)
    TT     <- T_full - p

    X_tilde <- matrix(1, nrow = TT, ncol = 1 + n * p)

    idx <- 2
    for (l in seq_len(p)) {
        for (j in seq_len(n)) {
            X_tilde[, idx] <- Y[(p - l + 1):(T_full - l), j]
            idx <- idx + 1
        }
    }

    y_list <- vector("list", n)
    X_list <- vector("list", n)

    for (i in seq_len(n)) {

        y_list[[i]] <- Y[(p + 1):T_full, i]

        if (i == 1) {
            X_list[[i]] <- X_tilde
        } else {
            W_i <- -Y[(p + 1):T_full, 1:(i - 1), drop = FALSE]
            X_list[[i]] <- cbind(W_i, X_tilde)
        }
    }

    var_names <- colnames(Y)
    if (!is.null(var_names)) names(y_list) <- var_names

    structure(list(
        y_list    = y_list,
        X_list    = X_list,
        n         = n,
        p         = p,
        TT        = TT,
        var_names = var_names
    ), class = "acpbvar_data")
}


#' Estimate residual variances from univariate AR fits
#'
#' For each variable, fits an AR(`ar_lags`) with intercept by ordinary least
#' squares and returns the mean of the squared residuals, as in the
#' replication code of Chan (2022). The resulting variances enter the
#' asymmetric Minnesota prior as scaling factors. Series too short for the
#' fit (fewer than `ar_lags + 3` observations) get their sample variance.
#'
#' @param y_list The object returned by [build_yX()], or its element `y_list`
#'   (a list of `n` response vectors), as in version 0.2.0.
#' @param ar_lags Integer; order of the univariate autoregression. Default `4`.
#' @param ar.lags Deprecated name of `ar_lags`, kept for code written for
#'   version 0.2.0; it gives a warning.
#'
#' @return An object of class `"acpbvar_s2"` (a list, with `print` and
#'   `summary` methods) with elements:
#'   \describe{
#'     \item{`s2`}{Numeric vector of length `n`; residual variances.}
#'     \item{`S`}{Diagonal matrix `diag(s2)`.}
#'     \item{`ar_lags`}{The order of the autoregressions.}
#'     \item{`source`}{Character vector of length `n`: `"AR"` or
#'       `"sample variance"` (series too short for the AR fit).}
#'     \item{`var_names`}{Variable names carried from [build_yX()], or `NULL`.}
#'   }
#'
#' @examples
#' sim <- simulate_var_example(n_obs = 120, seed = 1)
#' dat <- build_yX(sim$Y, p = 1L)
#' s2  <- build_s2(dat)
#' s2                          # AR(4) residual variances, one per variable;
#'                             # they scale the Minnesota prior
#' summary(s2)
#' @export
build_s2 <- function(y_list, ar_lags = 4, ar.lags) {
    if (!missing(ar.lags)) {
        warning("Argument `ar.lags` is deprecated; use `ar_lags` instead.", call. = FALSE)
        ar_lags <- ar.lags
    }
    if (inherits(y_list, "acpbvar_data")) y_list <- y_list$y_list
    if (!is.list(y_list) || length(y_list) < 1 || !all(vapply(y_list, is.numeric, logical(1))))
        stop("`y_list` must be a non-empty list of numeric vectors, as returned by build_yX().", call. = FALSE)
    check_count(ar_lags, "ar_lags", min = 1L)

    n  <- length(y_list)
    s2 <- numeric(n)
    src <- rep("AR", n)
    for (i in seq_len(n)) {
        y_i <- y_list[[i]]
        if (length(y_i) <= ar_lags + 2) {
            s2[i] <- stats::var(y_i)        # too short for the AR fit: fall back to the sample variance
            src[i] <- "sample variance"
            next
        }
        # OLS AR(ar_lags) with intercept; s2 = mean of squared residuals,
        # as in get_resid_var.m of Chan (2022)
        E   <- stats::embed(y_i, ar_lags + 1)
        fit <- stats::lm.fit(cbind(1, E[, -1, drop = FALSE]), E[, 1])
        s2[i] <- mean(fit$residuals^2)
    }
    S <- diag(s2, nrow = n)

    structure(list(
        s2        = s2,
        S         = S,
        ar_lags   = as.integer(ar_lags),
        source    = src,
        var_names = names(y_list)
    ), class = "acpbvar_s2")
}
