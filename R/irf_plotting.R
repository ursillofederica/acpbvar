#' Plot posterior impulse responses with credible bands
#'
#' Draws the posterior median impulse response of each selected variable to
#' each selected shock, with nested credible bands (by default 68% and 90%).
#' Two layouts are available: a matrix with shocks in columns and variables in
#' rows (`layout = "matrix"`), and rows of panels, one row per shock, with the
#' variable as panel title (`layout = "row"`). A second set of responses
#' (`ref`), for example the true responses of a simulated process or the
#' output of another package, can be overlaid. `plot()` on the object
#' returned by [collect_irfs()] calls this function; `plot_irfs()` also
#' accepts a plain four-dimensional array.
#'
#' @param irfs A four-dimensional array of impulse responses as returned by
#'   [collect_irfs()] (variable x horizon x shock x draw).
#' @param vars,shocks Which variables and shocks to plot: integer indices or
#'   names matching the dimnames of `irfs`. Default `NULL` plots all.
#' @param var_names Optional character vector of variable names of length
#'   `n`; defaults to the dimnames of `irfs`, or `"Var i"`.
#' @param shock_names Optional character vector of shock names of length
#'   `n_shocks`; defaults to the dimnames of `irfs`, or `"Shock k"`.
#' @param bands Credibility levels of the nested equal-tailed bands, in
#'   increasing order. Default `c(0.68, 0.90)`.
#' @param probs Optional two-element vector of quantiles defining a single
#'   band, as in version 0.2.0 (for example `c(0.16, 0.84)`); if given, it
#'   replaces `bands`.
#' @param layout `"auto"` (default: `"matrix"` with more than one shock,
#'   `"row"` with one), `"matrix"` or `"row"`.
#' @param ref Optional responses to overlay: either a four-dimensional array
#'   with the same variables and horizons as `irfs` (subset with the same
#'   `vars` and `shocks`), or a three-dimensional array (variable x horizon x
#'   draw) when a single shock is plotted. A one-draw array is drawn as a
#'   dashed line; with several draws, the dashed median and dotted bounds of
#'   the outermost band are drawn.
#' @param ref_label Legend label of `ref`. Default `"reference"`.
#' @param legend Logical; draw the legend below the panels. Default `TRUE`.
#' @param col_med Colour of the posterior median line.
#' @param col_band Colour of the credible bands.
#' @param col_ref Colour of the overlaid responses.
#' @param alpha_band Transparency of the bands, one value per band from the
#'   innermost outwards. Default `c(0.45, 0.20)` (recycled if needed).
#' @param xlab Label of the horizon axis. Default `"Horizon"`.
#' @param ylab Label of the response axis. Default `""`.
#' @param main_cex Scaling factor for titles and labels. Default `0.9`.
#' @param ncol Number of panels per row in the `"row"` layout. Default: all
#'   variables in one row up to four, otherwise three per row.
#' @param mfrow Kept from version 0.2.0: if given, panels are arranged in this
#'   grid with one title per panel, as in the `"row"` layout.
#'
#' @return Called for its side effect (a figure in base R graphics).
#'   Invisibly returns `NULL`.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 120, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 200L, var_names = sim$var_names)
#' S    <- rbind(supply = c(1, -1, 0), demand = c(1, 1, 0), monetary = c(-1, -1, 1))
#' acc  <- sign_restrict(post, S, max_tries = 500L, verbose = FALSE)
#' irfs <- collect_irfs(acc, H = 8L)
#'
#' plot(irfs)                                 # matrix: shocks in columns
#' plot(irfs, shocks = "monetary")            # one shock: a row of panels
#' plot(irfs, layout = "row")                 # one row per shock
#'
#' # overlay the true responses of the simulated process
#' irf_true <- compute_irf(sim$impact_true, cbind(sim$intercept_true, sim$B_true), H = 8L)
#' plot(irfs, shocks = "monetary", ref = irf_true[, , 3, drop = FALSE],
#'      ref_label = "true response")
#' @export
plot_irfs <- function(irfs, vars = NULL, shocks = NULL,
                      var_names = NULL, shock_names = NULL,
                      bands = c(0.68, 0.90), probs = NULL,
                      layout = c("auto", "matrix", "row"),
                      ref = NULL, ref_label = "reference", legend = TRUE,
                      col_med = "#1F3A5F", col_band = "#4A78A8", col_ref = "#B23A48",
                      alpha_band = c(0.45, 0.20), xlab = "Horizon", ylab = "",
                      main_cex = 0.9, ncol = NULL, mfrow = NULL) {

    layout <- match.arg(layout)
    if (!is.array(irfs) || length(dim(irfs)) != 4)
        stop("`irfs` must be the 4-dimensional array returned by collect_irfs() ",
             "(variable x horizon x shock x draw).", call. = FALSE)
    if (!is.null(probs)) {
        if (length(probs) != 2 || !is.numeric(probs) || any(probs < 0 | probs > 1) || probs[1] >= probs[2])
            stop("`probs` must be two increasing values in [0, 1], e.g. c(0.16, 0.84).", call. = FALSE)
        qlo <- probs[1]; qhi <- probs[2]
        band_lab <- paste0(100 * probs[1], "-", 100 * probs[2], "% band")
    } else {
        if (!is.numeric(bands) || length(bands) < 1 || any(bands <= 0 | bands >= 1) || is.unsorted(bands, strictly = TRUE))
            stop("`bands` must be increasing credibility levels in (0, 1), e.g. c(0.68, 0.90).", call. = FALSE)
        qlo <- (1 - bands) / 2; qhi <- 1 - qlo
        band_lab <- paste0(100 * bands, "% band")
    }
    if (!is.logical(legend) || length(legend) != 1 || is.na(legend))
        stop("`legend` must be TRUE or FALSE.", call. = FALSE)
    nb <- length(qlo)
    alpha_band <- rep_len(alpha_band, nb)

    dn <- dimnames(irfs)
    if (is.null(var_names))   var_names   <- if (!is.null(dn[[1]])) dn[[1]] else paste0("Var ", seq_len(dim(irfs)[1]))
    cum <- attr(irfs, "cumulative")
    if (length(cum) && !is.null(dn[[1]]) && length(var_names) == dim(irfs)[1])
        var_names <- ifelse(dn[[1]] %in% cum, paste0(var_names, " (cumulative)"), var_names)
    if (is.null(shock_names)) shock_names <- if (!is.null(dn[[3]])) dn[[3]] else paste0("Shock ", seq_len(dim(irfs)[3]))
    if (length(var_names) != dim(irfs)[1])
        stop("`var_names` must have length ", dim(irfs)[1], ".", call. = FALSE)
    if (length(shock_names) != dim(irfs)[3])
        stop("`shock_names` must have length ", dim(irfs)[3], ".", call. = FALSE)

    vars   <- resolve_index(vars,   var_names,   "vars")
    shocks <- resolve_index(shocks, shock_names, "shocks")

    a <- unclass(irfs)[vars, , shocks, , drop = FALSE]
    var_names   <- var_names[vars]
    shock_names <- shock_names[shocks]
    n <- dim(a)[1]; H1 <- dim(a)[2]; n_sh <- dim(a)[3]
    horiz <- 0:(H1 - 1)

    if (!is.null(ref)) {
        if (!is.array(ref) || !(length(dim(ref)) %in% c(3, 4)))
            stop("`ref` must be a 4-d array (variable x horizon x shock x draw) or, for a single shock, ",
                 "a 3-d array (variable x horizon x draw).", call. = FALSE)
        if (length(dim(ref)) == 3) {
            if (n_sh != 1)
                stop("A 3-d `ref` can only be overlaid when a single shock is plotted.", call. = FALSE)
            ref <- array(ref, c(dim(ref)[1:2], 1, dim(ref)[3]))
            ref <- ref[vars, , , , drop = FALSE]
        } else {
            ref <- unclass(ref)[vars, , shocks, , drop = FALSE]
        }
        if (dim(ref)[2] != H1)
            stop("`ref` has ", dim(ref)[2], " horizons but `irfs` has ", H1, ".", call. = FALSE)
    }

    # summaries: median and one lower/upper pair per band
    med <- apply(a, c(1, 2, 3), stats::median)
    lo  <- lapply(qlo, function(q) apply(a, c(1, 2, 3), stats::quantile, probs = q))
    hi  <- lapply(qhi, function(q) apply(a, c(1, 2, 3), stats::quantile, probs = q))
    if (!is.null(ref)) {
        ref_one <- dim(ref)[4] == 1
        ref_med <- apply(ref, c(1, 2, 3), stats::median)
        if (!ref_one) {
            ref_lo <- apply(ref, c(1, 2, 3), stats::quantile, probs = qlo[nb])
            ref_hi <- apply(ref, c(1, 2, 3), stats::quantile, probs = qhi[nb])
        }
    }

    fills <- vapply(seq_len(nb), function(b) grDevices::adjustcolor(col_band, alpha.f = alpha_band[b]), "")
    col_grid <- "grey92"

    panel <- function(j, k, x_axis = TRUE, title = NULL) {
        yl <- range(unlist(lapply(lo, function(z) z[j, , k])), unlist(lapply(hi, function(z) z[j, , k])), 0,
                    if (!is.null(ref)) c(ref_med[j, , k], if (!ref_one) c(ref_lo[j, , k], ref_hi[j, , k])))
        graphics::plot(horiz, med[j, , k], type = "n", ylim = yl, axes = FALSE, xlab = "", ylab = "")
        graphics::abline(h = pretty(yl), col = col_grid, lwd = 1)
        graphics::abline(v = pretty(horiz), col = col_grid, lwd = 1)
        for (b in rev(seq_len(nb)))
            graphics::polygon(c(horiz, rev(horiz)), c(lo[[b]][j, , k], rev(hi[[b]][j, , k])),
                              col = fills[b], border = NA)
        graphics::abline(h = 0, col = "grey40", lwd = 1)
        if (!is.null(ref)) {
            if (!ref_one) {
                graphics::lines(horiz, ref_lo[j, , k], col = col_ref, lty = 3)
                graphics::lines(horiz, ref_hi[j, , k], col = col_ref, lty = 3)
            }
            graphics::lines(horiz, ref_med[j, , k], col = col_ref, lty = 2, lwd = 1.6)
        }
        graphics::lines(horiz, med[j, , k], col = col_med, lwd = 2)
        graphics::axis(2, las = 1, col = NA, col.ticks = "grey60", cex.axis = 0.8, tcl = -0.25)
        if (x_axis) graphics::axis(1, at = pretty(horiz), col = NA, col.ticks = "grey60", cex.axis = 0.8, tcl = -0.25)
        if (!is.null(title)) graphics::title(title, cex.main = main_cex, font.main = 1, adj = 0, line = 0.6)
    }

    draw_legend <- function() {
        op2 <- graphics::par(mar = c(0, 0, 0, 0))
        on.exit(graphics::par(op2))
        graphics::plot.new()
        lab <- c("posterior median", band_lab)
        lwd <- c(2, rep(8, nb)); lty <- rep(1, nb + 1); col <- c(col_med, fills)
        if (!is.null(ref)) { lab <- c(lab, ref_label); lwd <- c(lwd, 1.6); lty <- c(lty, 2); col <- c(col, col_ref) }
        cx <- 0.85 * main_cex / 0.9
        graphics::legend("center", legend = lab, lwd = lwd, lty = lty, col = col, horiz = TRUE,
                         bty = "n", cex = cx, seg.len = 1.8, x.intersp = 0.8,
                         text.width = max(graphics::strwidth(lab, cex = cx)))
    }

    op <- graphics::par(no.readonly = TRUE)
    on.exit({ graphics::par(op); graphics::layout(1) })
    use_row <- !is.null(mfrow) || layout == "row" || (layout == "auto" && n_sh == 1)

    if (!use_row) {
        # matrix: shocks in columns, variables in rows, labels on the margins
        m <- matrix(seq_len(n * n_sh), n, n_sh, byrow = TRUE)
        if (legend) m <- rbind(m, rep(n * n_sh + 1L, n_sh))
        if (legend) graphics::layout(m, heights = c(rep(1, n), graphics::lcm(1.1))) else graphics::layout(m)
        graphics::par(mar = c(1.8, 3.4, 1.2, 0.8), oma = c(1.4, 2.6, 2.2, 0))
        for (j in seq_len(n)) for (k in seq_len(n_sh)) {
            panel(j, k, x_axis = (j == n))
            if (j == 1) graphics::mtext(shock_names[k], side = 3, line = 1, cex = main_cex, font = 2)
            if (k == 1) graphics::mtext(var_names[j], side = 2, line = 3.4, cex = main_cex, font = 2)
        }
        if (legend) draw_legend()
        graphics::mtext(xlab, side = 1, outer = TRUE, line = 0.2, cex = 0.85 * main_cex / 0.9)
        if (nzchar(ylab)) graphics::mtext(ylab, side = 2, outer = TRUE, line = 1.2, cex = 0.85 * main_cex / 0.9)
    } else {
        # rows: one row (or block of rows) per shock, a title per panel
        if (!is.null(mfrow)) {
            nr <- mfrow[1]; nc <- mfrow[2]
        } else {
            nc <- if (!is.null(ncol)) ncol else if (n <= 4) n else 3L
            nr <- ceiling(n / nc) * n_sh
        }
        n_pan <- n * n_sh
        idx <- c(seq_len(n_pan), rep(0L, max(nr * nc - n_pan, 0L)))[seq_len(nr * nc)]
        m <- matrix(idx, nr, nc, byrow = TRUE)
        if (legend) m <- rbind(m, rep(n_pan + 1L, nc))
        if (legend) graphics::layout(m, heights = c(rep(1, nr), graphics::lcm(1.1))) else graphics::layout(m)
        graphics::par(mar = c(2.4, 3.4, 2, 0.8), oma = c(1.2, if (nzchar(ylab)) 1.8 else 0, 0, 0))
        for (k in seq_len(n_sh)) for (j in seq_len(n))
            panel(j, k, title = if (n_sh == 1) var_names[j] else paste0(var_names[j], " (", shock_names[k], " shock)"))
        if (legend) draw_legend()
        graphics::mtext(xlab, side = 1, outer = TRUE, line = 0, cex = 0.85 * main_cex / 0.9)
        if (nzchar(ylab)) graphics::mtext(ylab, side = 2, outer = TRUE, line = 0.4, cex = 0.85 * main_cex / 0.9)
    }

    invisible(NULL)
}

# integer or character selection against a vector of names (internal)
resolve_index <- function(x, names, arg) {
    if (is.null(x)) return(seq_along(names))
    if (is.character(x)) {
        idx <- match(x, names)
        if (anyNA(idx))
            stop("`", arg, "` contains names not found: ", paste(x[is.na(idx)], collapse = ", "),
                 ". Available: ", paste(names, collapse = ", "), ".", call. = FALSE)
        return(idx)
    }
    if (!is.numeric(x) || anyNA(x) || any(x != as.integer(x)) || any(x < 1 | x > length(names)))
        stop("`", arg, "` must be names or integer indices between 1 and ", length(names), ".", call. = FALSE)
    as.integer(x)
}
