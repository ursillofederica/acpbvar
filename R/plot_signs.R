#' Plot the posterior of the identified impact responses
#'
#' Draws, for the accepted draws returned by [sign_restrict()], the posterior
#' distribution of the impact response (horizon 0) of each variable to each
#' identified shock: a histogram with the posterior median and the bounds of
#' an equal-tailed credible interval, in a matrix with shocks in columns and
#' variables in rows. Panels whose sign is restricted on impact carry the
#' imposed sign in the top-right corner.
#'
#' @param x An object returned by [sign_restrict()].
#' @param y Not used.
#' @param vars,shocks Variables and shocks to plot: names or integer indices.
#'   Default `NULL`: all variables and the identified shocks.
#' @param probs Two increasing quantile levels for the interval. Default
#'   `c(0.05, 0.95)`.
#' @param breaks Number of histogram cells (passed to [graphics::hist()]).
#'   Default `30`.
#' @param col Colour of the histograms. Default `"#4A78A8"`.
#' @param main_cex Scaling factor for labels. Default `0.9`.
#' @param ... Not used.
#'
#' @return Called for its side effect (a figure in base R graphics).
#'   Invisibly returns `NULL`.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 120, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 200L, var_names = sim$var_names, verbose = FALSE)
#' S    <- rbind(supply = c(1, -1, 0), demand = c(1, 1, 0), monetary = c(-1, -1, 1))
#' acc  <- sign_restrict(post, S, max_tries = 500L, verbose = FALSE)
#' plot(acc)
#' plot(acc, shocks = "monetary")
#' @export
plot.acpbvar_signs <- function(x, y, vars = NULL, shocks = NULL, probs = c(0.05, 0.95),
                               breaks = 30, col = "#4A78A8", main_cex = 0.9, ...) {
    check_accepted(x)
    if (!is.numeric(probs) || length(probs) != 2 || any(probs < 0 | probs > 1) || probs[1] >= probs[2])
        stop("`probs` must be two increasing values in [0, 1], e.g. c(0.05, 0.95).", call. = FALSE)

    imp <- simplify2array(lapply(x, `[[`, "impact"))          # n x n x draws
    n   <- dim(imp)[1]
    n_id <- attr(x, "n_id"); if (is.null(n_id)) n_id <- n
    vn <- attr(x, "var_names"); if (is.null(vn)) vn <- paste0("Var ", seq_len(n))
    sn <- attr(x, "shock_names"); if (is.null(sn)) sn <- character(0)
    if (length(sn) < n) sn <- c(sn, paste0("Shock ", seq(length(sn) + 1L, n)))
    S0 <- attr(x, "S_impact")

    vars   <- resolve_index(vars, vn, "vars")
    shocks <- if (is.null(shocks)) seq_len(n_id) else resolve_index(shocks, sn, "shocks")
    nv <- length(vars); ns <- length(shocks)

    col_fill <- grDevices::adjustcolor(col, alpha.f = 0.55)
    col_med <- "#1F3A5F"; col_grid <- "grey92"; cx <- 0.85 * main_cex / 0.9

    op <- graphics::par(no.readonly = TRUE)
    on.exit({ graphics::par(op); graphics::layout(1) })
    m <- rbind(matrix(seq_len(nv * ns), nv, ns, byrow = TRUE), rep(nv * ns + 1L, ns))
    graphics::layout(m, heights = c(rep(1, nv), graphics::lcm(1.1)))
    graphics::par(mar = c(2, 2.2, 1.2, 0.8), oma = c(1.4, 2.6, 2.2, 0))

    for (j in seq_len(nv)) for (k in seq_len(ns)) {
        v <- vars[j]; s <- shocks[k]
        z <- imp[v, s, ]
        h <- graphics::hist(z, breaks = breaks, plot = FALSE)
        q <- stats::quantile(z, c(probs[1], 0.5, probs[2]), names = FALSE)
        xl <- range(h$breaks, 0)
        graphics::plot(NA, xlim = xl, ylim = c(0, max(h$counts)), axes = FALSE, xlab = "", ylab = "")
        graphics::abline(v = pretty(xl), col = col_grid)
        graphics::rect(h$breaks[-length(h$breaks)], 0, h$breaks[-1], h$counts, col = col_fill, border = "white")
        graphics::abline(v = 0, col = "grey40")
        graphics::abline(v = q[c(1, 3)], col = col_med, lty = 2)
        graphics::abline(v = q[2], col = col_med, lwd = 2)
        graphics::axis(1, col = NA, col.ticks = "grey60", cex.axis = 0.8, tcl = -0.25)
        if (!is.null(S0) && s <= nrow(S0) && S0[s, v] != 0)
            graphics::mtext(if (S0[s, v] > 0) "restricted > 0" else "restricted < 0",
                            side = 3, line = 0.1, adj = 1, cex = 0.7 * cx, col = "#B23A48")
        if (j == 1) graphics::mtext(sn[s], side = 3, line = 1, cex = main_cex, font = 2)
        if (k == 1) graphics::mtext(vn[v], side = 2, line = 0.8, cex = main_cex, font = 2)
    }
    graphics::par(mar = c(0, 0, 0, 0))
    graphics::plot.new()
    lab <- c("posterior median", paste0(100 * (probs[2] - probs[1]), "% interval"), "accepted draws")
    graphics::legend("center", legend = lab, lwd = c(2, 1, 8), lty = c(1, 2, 1),
                     col = c(col_med, col_med, col_fill), horiz = TRUE, bty = "n", cex = cx,
                     seg.len = 1.8, x.intersp = 0.8, text.width = max(graphics::strwidth(lab, cex = cx)))
    graphics::mtext("Impact response (horizon 0)", side = 1, outer = TRUE, line = 0.2, cex = cx)
    invisible(NULL)
}
