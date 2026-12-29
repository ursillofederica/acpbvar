# Internal helpers for the console output of print and summary methods.
# All output goes through cat() to standard output, so that print() and
# summary() can be captured with capture.output() and appear in knitr chunks.
# cli is used only for formatting (rules, bold, grey); it drops colours
# and falls back to ASCII where the output device does not support them.

out_width <- function() min(getOption("width", 80L), 78L)

# Header: a rule with the object name on the left and an optional detail on the right
out_header <- function(title, detail = NULL) {
    cat(cli::rule(left = cli::style_bold(title),
                  right = if (is.null(detail)) "" else detail,
                  width = out_width()), "\n", sep = "")
}

# One labelled line, labels aligned in a column; long text wraps under the text column
out_line <- function(label, text, label_width = 17L) {
    lab  <- formatC(label, width = -label_width, flag = "-")
    body <- strwrap(text, width = out_width() - label_width)
    if (length(body) == 0) body <- ""
    cat(lab, body[1], "\n", sep = "")
    if (length(body) > 1)
        cat(paste0(strrep(" ", label_width), body[-1], "\n"), sep = "")
}

# Closing hint on what to do next, in grey
out_next <- function(...) {
    cat(cli::col_grey(paste0("next: ", paste(c(...), collapse = ", "))), "\n", sep = "")
}

# Footnote in grey
out_note <- function(text) {
    cat(cli::col_grey(strwrap(text, width = out_width())), sep = "\n")
}

# Numbers: fixed decimals for tables, significant digits for scalars
fmt_fix <- function(x, digits = 3) formatC(x, format = "f", digits = digits)
fmt_sig <- function(x, digits = 4) format(signif(x, digits), scientific = FALSE, trim = TRUE)

# Print a numeric matrix as an aligned table (row names left, numbers right)
out_table <- function(m, digits = 3, row_label_width = NULL, marks = NULL) {
    rn <- rownames(m); if (is.null(rn)) rn <- rep("", nrow(m))
    cn <- colnames(m); if (is.null(cn)) cn <- rep("", ncol(m))
    body <- matrix(fmt_fix(m, digits), nrow(m), ncol(m))
    w <- pmax(nchar(cn), apply(body, 2, function(z) max(nchar(z))))
    lw <- if (is.null(row_label_width)) max(nchar(rn), 1L) else row_label_width
    pad_left <- function(z, k) paste0(strrep(" ", pmax(k - nchar(z), 0L)), z)
    cat(sprintf("%-*s", lw, ""), paste0("  ", mapply(pad_left, cn, w)), "\n", sep = "")
    if (is.null(marks)) marks <- rep("", nrow(m))
    for (i in seq_len(nrow(m)))
        cat(sprintf("%-*s", lw, rn[i]), paste0("  ", mapply(pad_left, body[i, ], w)),
            if (nzchar(marks[i])) paste0(" ", marks[i]), "\n", sep = "")
}

# Wording for the optimiser convergence code
conv_text <- function(code) {
    if (identical(as.integer(code), 0L)) "optimiser converged"
    else paste0("optimiser did NOT converge (code ", code, ")")
}

elicit_text <- function(elicit) {
    if (identical(elicit, "reduced")) "elicited on the reduced form" else "elicited on the structural form"
}

# "1 lag", "2 lags"
n_lags <- function(p) paste0(p, if (identical(as.integer(p), 1L)) " lag" else " lags")
