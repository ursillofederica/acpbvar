#' Posterior simulation for the asymmetric A-form BVAR
#'
#' End-to-end wrapper: prepares the equation-by-equation responses and
#' regressors, fits univariate AR variance estimates, optimises the Minnesota
#' tightness via Empirical Bayes, constructs the asymmetric prior, and runs
#' draws `R` independent posterior samples, equation by equation.
#'
#' @param Y The observations on the endogenous variables, `T x n`, one
#'   column per variable: a numeric matrix, a data frame with numeric
#'   columns, or a multivariate time series (`ts`). Row names (for example
#'   dates) and the time attributes of a `ts` are kept and returned by
#'   [fitted()] and [residuals()].
#' @param p VAR lag order.
#' @param R Number of posterior draws to retain.
#' @param kappa3 Intercept prior variance, passed to [build_prior_asym()].
#' @param unit_root_mean Logical; whether to centre the first own-lag prior
#'   at one. Default `FALSE`.
#' @param elicit Where the Minnesota prior on the lag coefficients is
#'   elicited: `"structural"` (default) places it directly on the structural
#'   coefficients; `"reduced"` places it on the reduced-form coefficients and
#'   derives the implied structural hyperparameters (Chan 2022, Online
#'   Supplement, Section 2), as in the replication code of Chan's empirical
#'   application. Passed to [build_prior_asym()] and [optim_hyper()].
#' @param var_names Optional character vector of variable names of length
#'   `n`. Default: the column names of `Y`, if any. Stored in the returned
#'   spec and used by all printed output and figures.
#' @param seed Optional integer seed passed to [set.seed()] before drawing.
#'   Default `NULL`: the random number generator is left untouched, so set the
#'   seed yourself before the call if you need reproducibility.
#' @param verbose Logical; show a progress bar while drawing (interactive
#'   sessions only). Default `TRUE`.
#'
#' @details With `verbose = TRUE`, interactive sessions show a progress bar
#'   while drawing; `options(acpbvar.progress = FALSE)` turns it off globally.
#' @return An object of class `"acpbvar_post"` (a list, with `print`, `summary`,
#'   `plot`, `coef`, `fitted`, `residuals`, `nobs`, `hyper` and
#'   `as.data.frame` methods) with `samples` (the posterior draws of `theta` and
#'   `sigma2`), `spec` (sampler configuration, optimised tightness, log
#'   marginal likelihood, the `convergence` code returned by [stats::optim()]
#'   for the hyperparameter search, residual variances, variable names), and `dat`
#'   (the prepared response/regressor objects).
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 120, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 200L)
#'
#' post                        # specification and Empirical Bayes hyperparameters
#' summary(post)               # coefficients equation by equation
#' hyper(post)                 # kappa1, kappa2 and the optimiser's status
#' @export
post_sim <- function(Y, p, R,
                     kappa3 = 100, unit_root_mean = FALSE,
                     elicit = c("structural", "reduced"),
                     var_names = NULL, seed = NULL, verbose = TRUE) {

    elicit <- match.arg(elicit)
    yy   <- as_Y(Y, fun = "post_sim")
    Y    <- yy$Y
    if (is.null(var_names)) var_names <- colnames(Y)
    check_count(p, "p", min = 1L, max = nrow(Y) - 1L)
    check_count(R, "R", min = 1L)
    check_positive(kappa3, "kappa3")
    if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose))
        stop("`verbose` must be TRUE or FALSE.", call. = FALSE)
    if (!is.null(var_names) && length(var_names) != ncol(Y))
        stop("`var_names` must have one name per column of `Y` (", ncol(Y), "); got ",
             length(var_names), ".", call. = FALSE)

    n     <- ncol(Y)
    if (!is.null(seed)) {
        check_count(seed, "seed", min = -.Machine$integer.max, max = .Machine$integer.max)
        set.seed(seed)
    }

    dat   <- build_yX(Y, p)
    s2out <- build_s2(dat$y_list)

    opt <- optim_hyper(dat$y_list, dat$X_list, p, s2out$s2,
                       kappa3, unit_root_mean, elicit = elicit)
    if (opt$convergence != 0)
        warning(sprintf("optim_hyper did not converge (code %d); kappa estimates may be unreliable.",
                        opt$convergence), call. = FALSE)

    prior <- build_prior_asym(dat$y_list, p, s2out$s2,
                              opt$kappa1, opt$kappa2, kappa3, unit_root_mean,
                              elicit = elicit)


    # Posterior quantities do not depend on the draw: computed once per equation
    post_list <- lapply(seq_len(n), function(i)
        posterior_eq(dat$y_list[[i]], dat$X_list[[i]],
                     prior$nu[i], prior$m[[i]], prior$V[[i]], prior$S[i]))

    samples <- list(
        theta  = vector("list", R),
        sigma2 = matrix(NA, R, n)
    )

    show_pb <- verbose && isTRUE(getOption("acpbvar.progress", getOption("mcmc.pb", TRUE))) && interactive()
    if (show_pb) {
        pb <- utils::txtProgressBar(min = 0, max = R, style = 3)
        on.exit(try(close(pb), silent = TRUE), add = TRUE)
    }

    for (i in seq_len(R)) {

        post <- draw_all(post_list)

        samples$theta[[i]]  <- post$theta
        samples$sigma2[i, ] <- post$sigma2

        if (show_pb && ((i %% 10L) == 0L || i == R)) {
            utils::setTxtProgressBar(pb, i)
            utils::flush.console()
        }
    }
    structure(list(
        samples = samples,
        spec    = list(
            n         = n,
            p         = p,
            TT        = dat$TT,
            R         = R,
            kappa     = c(kappa1 = opt$kappa1, kappa2 = opt$kappa2),
            log_ml    = opt$log_ml,
            convergence = opt$convergence,
            s2        = s2out$s2,
            elicit    = elicit,
            var_names = var_names,
            time      = yy$time,
            kappa3    = kappa3,
            unit_root_mean = unit_root_mean
        ),
        dat = dat
    ), class = "acpbvar_post")
}
