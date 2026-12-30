#' Print, summary and plot methods for acpbvar objects
#'
#' [post_sim()] returns an object of class `"acpbvar_post"`,
#' [sign_restrict()] an object of class `"acpbvar_signs"` and
#' [collect_irfs()] an object of class `"acpbvar_irf"`. All three remain the
#' plain list or array documented in the respective function (subsetting an
#' `"acpbvar_irf"` with `[` gives a plain array); the classes only add the
#' methods below. `summary()` on the posterior reports the specification and
#' the posterior of the reduced-form coefficients equation by equation (as
#' returned by [coef.acpbvar_post()], with standard deviation and quantiles;
#' an asterisk marks coefficients whose equal-tailed credible interval
#' between the outer `probs` excludes zero) and of the structural error
#' variances; on the accepted draws, the
#' acceptance and the identified impact responses (posterior median and band).
#'
#' @param x,object An object of the corresponding class.
#' @param horizons Integer vector of horizons to summarise (default all).
#' @param equations For `summary` on the posterior: the equations whose
#'   reduced-form coefficients are tabulated, as names or indices. Default
#'   `NULL` means all.
#' @param probs Quantiles to report. For `summary` on the posterior and on
#'   the accepted draws: three levels (lower, centre, upper), default
#'   `c(0.05, 0.5, 0.95)`; on impulse responses, any levels, default
#'   `c(0.16, 0.5, 0.84)`.
#' @param vars,shocks Variables and shocks to summarise or plot: integer
#'   indices or names. Default `NULL` means all.
#' @param digits Number of digits when printing a summary.
#' @param ... For `plot`, further arguments passed to [plot_irfs()], which
#'   documents them all (for example `layout`, `bands`, `ref`, `ref_label`);
#'   ignored otherwise.
#'
#' @return `print` methods return their argument invisibly. `summary`
#'   methods return objects of class `"summary.acpbvar_post"`,
#'   `"summary.acpbvar_signs"` and `"summary.acpbvar_irf"`, printed by their
#'   own `print` methods; for impulse responses, a list with one element per
#'   selected shock, each a list of `probs x horizons` matrices, one per
#'   selected variable. `plot` returns `NULL` invisibly.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 120, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 200L, var_names = sim$var_names)
#' post
#' S    <- rbind(supply = c(1, -1, 0), demand = c(1, 1, 0), monetary = c(-1, -1, 1))
#' acc  <- sign_restrict(post, S, max_tries = 500L, verbose = FALSE)
#' acc
#' irfs <- collect_irfs(acc, H = 8L)
#' irfs
#' summary(irfs, vars = "output", shocks = "monetary", horizons = c(0, 4, 8))
#' plot(irfs, shocks = "monetary")
#' @name acpbvar-methods
NULL

#' @rdname acpbvar-methods
#' @export
print.acpbvar_post <- function(x, ...) {
    sp <- x$spec
    out_header("acpbvar posterior", "post_sim()")
    out_line("Model", paste0(sp$n, " variables, ", n_lags(sp$p), ", ", sp$TT, " effective observations"))
    out_line("Draws", paste0(sp$R, " exact draws from the posterior (no MCMC)"))
    out_line("Prior", paste0("asymmetric conjugate, ", elicit_text(sp$elicit)))
    out_line("Hyperparameters", paste0("kappa1 = ", fmt_sig(sp$kappa[["kappa1"]]), ", kappa2 = ",
                                       fmt_sig(sp$kappa[["kappa2"]]), " (Empirical Bayes, ",
                                       conv_text(sp$convergence), ")"))
    out_line("Log marg. lik.", fmt_sig(sp$log_ml, 6))
    out_line("Variables", paste(var_labels(sp$var_names, sp$n), collapse = ", "))
    out_next("summary()", "sign_restrict()")
    invisible(x)
}

#' @rdname acpbvar-methods
#' @export
summary.acpbvar_post <- function(object, equations = NULL, probs = c(0.05, 0.5, 0.95), ...) {
    check_post(object)
    if (!is.numeric(probs) || length(probs) != 3 || any(probs < 0 | probs > 1) ||
        is.unsorted(probs, strictly = TRUE))
        stop("`probs` must be three increasing quantile levels in [0, 1] (lower, centre, upper).",
             call. = FALSE)
    sp <- object$spec
    vn <- var_labels(sp$var_names, sp$n)
    equations <- resolve_index(equations, vn, "equations")
    post_tab <- function(draws) {            # draws: one row per quantity, one column per draw
        t(apply(draws, 1, function(z) c(mean = mean(z), sd = stats::sd(z),
                                         stats::quantile(z, probs))))
    }
    tab <- post_tab(t(object$samples$sigma2))
    rownames(tab) <- vn
    d  <- rf_draws(object)
    cn <- coef_colnames(vn, sp$p)
    coefs <- lapply(equations, function(i) {
        m <- post_tab(d$B_rf[i, , , drop = TRUE])
        rownames(m) <- cn
        m
    })
    names(coefs) <- vn[equations]
    structure(list(spec = sp, coefficients = coefs, sigma2 = tab, probs = probs),
              class = "summary.acpbvar_post")
}

#' @rdname acpbvar-methods
#' @export
print.summary.acpbvar_post <- function(x, digits = 3, ...) {
    sp <- x$spec
    out_header("acpbvar posterior summary", "post_sim()")
    out_line("Model", paste0(sp$n, " variables, ", n_lags(sp$p), ", ", sp$TT, " effective observations, ",
                             sp$R, " exact draws"))
    out_line("Prior", paste0("asymmetric conjugate (Chan 2022), ", elicit_text(sp$elicit)))
    out_line("Hyperparameters", paste0("kappa1 = ", fmt_sig(sp$kappa[["kappa1"]]), ", kappa2 = ",
                                       fmt_sig(sp$kappa[["kappa2"]]), " (Empirical Bayes, ",
                                       conv_text(sp$convergence), ")"))
    out_line("Log marg. lik.", fmt_sig(sp$log_ml, 6))
    lev <- paste0(100 * (x$probs[3] - x$probs[1]), "%")
    for (eq in names(x$coefficients)) {
        m <- x$coefficients[[eq]]
        excl <- m[, 3] > 0 | m[, 5] < 0
        cat("\n")
        out_header(paste0("Equation: ", eq), "reduced form, posterior")
        out_table(m, digits = digits, marks = ifelse(excl, "*", ""))
    }
    if (length(x$coefficients))
        cat(cli::col_grey(paste0("* the ", lev, " equal-tailed credible interval excludes zero")), "\n", sep = "")
    cat("\nVariances of the structural errors (posterior)\n")
    out_table(x$sigma2, digits = digits)
    invisible(x)
}

#' @rdname acpbvar-methods
#' @export
print.acpbvar_signs <- function(x, ...) {
    R_tot <- attr(x, "R"); n_acc <- length(x)
    sn <- attr(x, "shock_names")
    out_header("acpbvar sign-identified draws", "sign_restrict()")
    out_line("Accepted", paste0(n_acc, " of ", R_tot, " posterior draws (",
                                sprintf("%.1f%%", 100 * n_acc / R_tot), ")"))
    out_line("Scheme", paste0("\"", attr(x, "method"), "\""))
    if (!is.null(sn)) out_line("Identified", paste(sn, collapse = ", "))
    nf <- length(attr(x, "failed_draws"))
    if (nf > 0) out_line("Dropped", paste0(nf, " draws with no admissible rotation within max_tries = ",
                                           attr(x, "max_tries")))
    out_next("summary()", "collect_irfs()")
    invisible(x)
}

#' @rdname acpbvar-methods
#' @export
summary.acpbvar_signs <- function(object, probs = c(0.05, 0.5, 0.95), ...) {
    if (!is.numeric(probs) || length(probs) != 3 || any(probs < 0 | probs > 1) ||
        is.unsorted(probs, strictly = TRUE))
        stop("`probs` must be three increasing quantile levels in [0, 1] (lower, centre, upper).",
             call. = FALSE)
    imp <- simplify2array(lapply(object, `[[`, "impact"))     # n x n x draws
    n <- dim(imp)[1]
    vn <- attr(object, "var_names"); if (is.null(vn)) vn <- paste0("Var ", seq_len(n))
    sn <- attr(object, "shock_names"); if (is.null(sn)) sn <- character(0)
    if (length(sn) < n) sn <- c(sn, paste0("Shock ", seq(length(sn) + 1L, n)))
    q <- apply(imp, c(1, 2), stats::quantile, probs = probs)    # 3 x n x n
    dimnames(q) <- list(paste0(100 * probs, "%"), vn, sn)
    structure(list(R = attr(object, "R"), accepted = length(object),
                   method = attr(object, "method"), max_tries = attr(object, "max_tries"),
                   n_tries = attr(object, "n_tries"), failed = length(attr(object, "failed_draws")),
                   n_id = if (!is.null(attr(object, "n_id"))) attr(object, "n_id") else length(attr(object, "shock_names")),
                   impact = q),
              class = "summary.acpbvar_signs")
}

#' @rdname acpbvar-methods
#' @export
print.summary.acpbvar_signs <- function(x, digits = 3, ...) {
    out_header("acpbvar sign-identification summary", "sign_restrict()")
    out_line("Accepted", paste0(x$accepted, " of ", x$R, " posterior draws (",
                                sprintf("%.1f%%", 100 * x$accepted / x$R), "), scheme \"", x$method, "\""))
    if (x$method == "per_draw") {
        if (length(x$n_tries) > 0)
            out_line("Rotations", paste0("per accepted draw: median ", stats::median(x$n_tries), ", mean ",
                                         format(mean(x$n_tries), digits = 3), ", max ", max(x$n_tries)))
        out_line("Dropped", paste0(x$failed, " draws (no admissible rotation within max_tries = ", x$max_tries, ")"))
    }
    q <- x$impact; pr <- dimnames(q)[[1]]
    k <- if (x$n_id > 0) seq_len(x$n_id) else seq_len(dim(q)[3])
    cat("\nImpact responses: posterior median [", pr[1], ", ", pr[3], "]\n", sep = "")
    cells <- matrix("", dim(q)[2], length(k), dimnames = list(dimnames(q)[[2]], dimnames(q)[[3]][k]))
    for (i in seq_len(dim(q)[2])) for (j in seq_along(k))
        cells[i, j] <- paste0(formatC(q[2, i, k[j]], format = "f", digits = digits, flag = " "), " [",
                              formatC(q[1, i, k[j]], format = "f", digits = digits, flag = " "), ", ",
                              formatC(q[3, i, k[j]], format = "f", digits = digits, flag = " "), "]")
    w  <- max(nchar(rownames(cells)))
    cw <- pmax(nchar(colnames(cells)), apply(cells, 2, function(z) max(nchar(z))))
    pad_right <- function(z, k) paste0(z, strrep(" ", pmax(k - nchar(z), 0L)))
    cat(sprintf("%-*s", w, ""), paste0("  ", mapply(pad_right, colnames(cells), cw)), "\n", sep = "")
    for (i in seq_len(nrow(cells)))
        cat(sprintf("%-*s", w, rownames(cells)[i]),
            paste0("  ", mapply(pad_right, cells[i, ], cw)), "\n", sep = "")
    if (x$n_id > 0 && x$n_id < dim(q)[3])
        out_note("Only the identified shocks are shown; the remaining columns of the impact matrix are not identified.")
    invisible(x)
}

#' @rdname acpbvar-methods
#' @export
print.acpbvar_irf <- function(x, ...) {
    d <- dim(x); dn <- dimnames(x)
    out_header("acpbvar impulse responses", "collect_irfs()")
    out_line("Dimensions", paste0(d[1], " variables x ", d[2], " horizons (0..", d[2] - 1, ") x ",
                                  d[3], " shocks x ", d[4], " accepted draws"))
    if (!is.null(dn[[1]])) out_line("Variables", paste(dn[[1]], collapse = ", "))
    if (!is.null(dn[[3]])) out_line("Shocks", paste(dn[[3]], collapse = ", "))
    cum <- attr(x, "cumulative")
    if (length(cum)) out_line("Cumulated", paste0(paste(cum, collapse = ", "),
                                                  " (responses summed over horizons 0..h)"))
    out_next("summary() for quantiles by horizon", "plot() for the figures", "as.data.frame() for a table")
    invisible(x)
}

#' @rdname acpbvar-methods
#' @export
summary.acpbvar_irf <- function(object, horizons = NULL, probs = c(0.16, 0.5, 0.84),
                                vars = NULL, shocks = NULL, ...) {
    if (!is.numeric(probs) || any(probs < 0 | probs > 1))
        stop("`probs` must be quantile levels in [0, 1].", call. = FALSE)
    d <- dim(object); dn <- dimnames(object)
    var_names   <- if (!is.null(dn[[1]])) dn[[1]] else paste0("Var ", seq_len(d[1]))
    shock_names <- if (!is.null(dn[[3]])) dn[[3]] else paste0("Shock ", seq_len(d[3]))
    vars   <- resolve_index(vars,   var_names,   "vars")
    shocks <- resolve_index(shocks, shock_names, "shocks")
    H <- d[2] - 1
    if (is.null(horizons)) horizons <- 0:H
    if (!is.numeric(horizons) || anyNA(horizons) || any(horizons != as.integer(horizons)) ||
        any(horizons < 0 | horizons > H))
        stop("`horizons` must be integers between 0 and ", H, ".", call. = FALSE)
    a <- unclass(object)
    out <- lapply(shocks, function(k) {
        res <- lapply(vars, function(v) {
            q <- apply(a[v, horizons + 1, k, , drop = FALSE], 2, stats::quantile, probs = probs)
            q <- matrix(q, nrow = length(probs),
                        dimnames = list(paste0(100 * probs, "%"), paste0("h", horizons)))
            q
        })
        names(res) <- var_names[vars]
        res
    })
    names(out) <- shock_names[shocks]
    structure(out, class = "summary.acpbvar_irf", cumulative = attr(object, "cumulative"))
}

#' @rdname acpbvar-methods
#' @export
print.summary.acpbvar_irf <- function(x, digits = 3, ...) {
    first <- TRUE
    for (k in names(x)) {
        for (v in names(x[[k]])) {
            if (!first) cat("\n")
            first <- FALSE
            what <- if (v %in% attr(x, "cumulative")) "Cumulative response of " else "Response of "
            out_header(paste0(what, v, " to ", k), "posterior quantiles")
            out_table(x[[k]][[v]], digits = digits)
        }
    }
    invisible(x)
}

#' @rdname acpbvar-methods
#' @export
plot.acpbvar_irf <- function(x, vars = NULL, shocks = NULL, ...) {
    plot_irfs(x, vars = vars, shocks = shocks, ...)
}
