#' Print and summary methods for the preparatory steps
#'
#' [build_yX()] returns an object of class `"acpbvar_data"`, [build_s2()] an
#' object of class `"acpbvar_s2"` and [optim_hyper()] an object of class
#' `"acpbvar_hyper"`. They remain the lists documented in the respective
#' functions; the classes add the methods below. [post_sim()] runs the three
#' steps internally, so most users never see these objects directly.
#'
#' @param x,object An object of the corresponding class.
#' @param ... Ignored.
#'
#' @return `print` methods return their argument invisibly. `summary`
#'   methods return an object of class `"summary.<class>"`, printed by its own
#'   `print` method.
#'
#' @examples
#' sim <- simulate_var_example(n_obs = 120, seed = 1)
#' dat <- build_yX(sim$Y, p = 2L)
#' dat
#' summary(dat)
#' s2  <- build_s2(dat$y_list)
#' s2
#' opt <- optim_hyper(dat$y_list, dat$X_list, p = 2L, s2 = s2$s2)
#' opt
#' @name acpbvar-prep-methods
NULL

var_labels <- function(names, n) if (is.null(names)) paste0("Var ", seq_len(n)) else names

# ---- acpbvar_data -------------------------------------------------------

#' @rdname acpbvar-prep-methods
#' @export
print.acpbvar_data <- function(x, ...) {
    out_header("acpbvar data", "build_yX()")
    out_line("Variables", paste0(x$n, ": ", paste(var_labels(x$var_names, x$n), collapse = ", ")))
    out_line("Lags", x$p)
    out_line("Observations", paste0(x$TT, " effective (", x$TT + x$p, " minus ", x$p, " initial)"))
    out_line("Equations", paste0(x$n, " structural equations, recursive in the column order of Y"))
    out_next("summary()", "build_s2()", "or post_sim() for the whole estimation")
    invisible(x)
}

#' @rdname acpbvar-prep-methods
#' @export
summary.acpbvar_data <- function(object, ...) {
    n <- object$n; p <- object$p
    tab <- cbind(contemporaneous = seq_len(n) - 1L,
                 intercept       = 1L,
                 lagged          = n * p,
                 total           = vapply(object$X_list, ncol, integer(1)))
    rownames(tab) <- var_labels(object$var_names, n)
    structure(list(n = n, p = p, TT = object$TT, regressors = tab),
              class = "summary.acpbvar_data")
}

#' @rdname acpbvar-prep-methods
#' @export
print.summary.acpbvar_data <- function(x, ...) {
    out_header("acpbvar data summary", "build_yX()")
    out_line("Model", paste0(x$n, " variables, ", n_lags(x$p), ", ", x$TT, " effective observations"))
    cat("\nRegressors per structural equation\n")
    tab <- x$regressors
    w <- max(nchar(rownames(tab)))
    cat(sprintf("%-*s  %15s  %9s  %6s  %5s\n", w, "", colnames(tab)[1], colnames(tab)[2],
                colnames(tab)[3], colnames(tab)[4]), sep = "")
    for (i in seq_len(nrow(tab)))
        cat(sprintf("%-*s  %15d  %9d  %6d  %5d\n", w, rownames(tab)[i],
                    tab[i, 1], tab[i, 2], tab[i, 3], tab[i, 4]), sep = "")
    out_note(paste("Equation i regresses variable i on the contemporaneous values of",
                   "variables 1, ..., i - 1 (entered with a minus sign), an intercept",
                   "and p lags of all variables."))
    invisible(x)
}

# ---- acpbvar_s2 ---------------------------------------------------------

#' @rdname acpbvar-prep-methods
#' @export
print.acpbvar_s2 <- function(x, ...) {
    n <- length(x$s2)
    out_header("acpbvar prior scales", "build_s2()")
    out_line("Method", paste0("residual variances of univariate AR(", x$ar_lags, ") fits"))
    m <- matrix(x$s2, ncol = 1, dimnames = list(var_labels(x$var_names, n), "variance"))
    out_table(m, digits = 4)
    if (any(x$source != "AR"))
        out_note(paste0("Sample variance used for ", paste(rownames(m)[x$source != "AR"], collapse = ", "),
                        ": series too short for the AR fit."))
    out_next("optim_hyper()")
    invisible(x)
}

#' @rdname acpbvar-prep-methods
#' @export
summary.acpbvar_s2 <- function(object, ...) {
    n <- length(object$s2)
    tab <- data.frame(variance = object$s2, sd = sqrt(object$s2), source = object$source,
                      row.names = var_labels(object$var_names, n))
    structure(list(ar_lags = object$ar_lags, table = tab), class = "summary.acpbvar_s2")
}

#' @rdname acpbvar-prep-methods
#' @export
print.summary.acpbvar_s2 <- function(x, ...) {
    out_header("acpbvar prior scales summary", "build_s2()")
    out_line("Method", paste0("residual variances of univariate AR(", x$ar_lags,
                              ") fits by least squares; they scale the Minnesota prior"))
    tab <- x$table
    m <- as.matrix(tab[, c("variance", "sd")])
    w <- max(nchar(rownames(tab)))
    cat(sprintf("%-*s  %10s  %10s  %s\n", w, "", "variance", "sd", "source"), sep = "")
    for (i in seq_len(nrow(tab)))
        cat(sprintf("%-*s  %10s  %10s  %s\n", w, rownames(tab)[i],
                    fmt_fix(m[i, 1], 4), fmt_fix(m[i, 2], 4), tab$source[i]), sep = "")
    invisible(x)
}

# ---- acpbvar_hyper ------------------------------------------------------

#' @rdname acpbvar-prep-methods
#' @export
print.acpbvar_hyper <- function(x, ...) {
    out_header("acpbvar hyperparameters", "Empirical Bayes")
    out_line("kappa1", paste0(fmt_sig(x$kappa1), "  (own lags)"))
    out_line("kappa2", paste0(fmt_sig(x$kappa2), "  (cross lags)"))
    out_line("Log marg. lik.", fmt_sig(x$log_ml, 6))
    out_line("Optimisation", conv_text(x$convergence))
    out_next("summary()", "post_sim()")
    invisible(x)
}

#' @rdname acpbvar-prep-methods
#' @export
summary.acpbvar_hyper <- function(object, ...) {
    structure(unclass(object), class = "summary.acpbvar_hyper")
}

#' @rdname acpbvar-prep-methods
#' @export
print.summary.acpbvar_hyper <- function(x, ...) {
    out_header("acpbvar hyperparameters summary", "Empirical Bayes")
    out_line("kappa1", paste0(fmt_sig(x$kappa1), "  (own-lag tightness)"))
    out_line("kappa2", paste0(fmt_sig(x$kappa2), "  (cross-lag tightness)"))
    if (!is.null(x$kappa3)) out_line("kappa3", paste0(fmt_sig(x$kappa3), "  (intercept prior variance, fixed)"))
    out_line("Log marg. lik.", paste0(fmt_sig(x$log_ml, 6), "  (maximised)"))
    out_line("Optimisation", paste0("Nelder-Mead in log(kappa); ", conv_text(x$convergence)))
    if (!is.null(x$init)) out_line("Starting values", paste0("kappa1 = ", fmt_sig(x$init[1]), ", kappa2 = ", fmt_sig(x$init[2])))
    if (!is.null(x$elicit)) out_line("Prior", paste0("asymmetric conjugate, ", elicit_text(x$elicit),
                                                     if (isTRUE(x$unit_root_mean)) "; first own lag centred at 1" else "; prior means at zero"))
    invisible(x)
}
