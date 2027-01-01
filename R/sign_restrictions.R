#' Verify a candidate impact matrix against a sign-restriction pattern
#'
#' Checks whether the column `k` of the candidate impact matrix satisfies the
#' sign pattern `S[k, ]`, for `k = 1, ..., n_id`. Entries of `S` equal to `+1`,
#' `-1`, or `0` denote respectively a positive, negative, or unrestricted sign
#' for the corresponding variable response.
#'
#' @param impact The candidate `n_var x n_shock` impact matrix.
#' @param S An `n_id x n_var` matrix of sign restrictions.
#' @param n_id Integer; number of identified shocks (defaults to `nrow(S)`).
#' @param tol Numeric tolerance below which violations are ignored.
#'
#' @return `TRUE` if the candidate satisfies the restrictions, otherwise
#'   `FALSE`.
#'
#' @keywords internal
check_sign <- function(impact, S, n_id, tol = 1e-12) {
    # impact: n_var x n_shock
    # S:      n_id  x n_var
    # S[k, j] = required sign for variable j under shock k
    # impact[j, k] = response of variable j to shock k
    for (k in seq_len(n_id)) {
        for (j in seq_len(ncol(S))) {
            if (S[k, j] ==  1 && impact[j, k] < -tol) return(FALSE)
            if (S[k, j] == -1 && impact[j, k] >  tol) return(FALSE)
        }
    }
    TRUE
}


#' Structural identification via sign restrictions (RRWZ algorithm)
#'
#' Implements the Rubio-Ramirez, Waggoner and Zha (2010, Theorem 9)
#' rotation algorithm for sign-restriction identification. For each retained
#' posterior draw of the reduced form, candidate rotations `Q` are drawn from
#' the Haar measure (via QR decomposition of a standard normal matrix, with
#' sign normalisation on the diagonal of `R`); for each candidate, all
#' `2^n_id` sign flips on the columns are checked against the restrictions,
#' and the first accepted rotation is stored.
#'
#' @param post A posterior object produced by [post_sim()].
#' @param mcmc Deprecated name of `post`, kept for code written for
#'   version 0.2.0; it gives a warning.
#' @param S Sign restrictions, with entries `+1`, `-1` or `0` (unrestricted).
#'   Either an `n_id x n_var` matrix (rows: identified shocks, columns:
#'   variables), imposed on the impulse responses at every horizon
#'   `0, ..., horizons`; or an `n_id x n_var x (horizons + 1)` array with one
#'   matrix per horizon, so that different signs can be imposed at different
#'   horizons (a slice of zeros leaves that horizon unrestricted). Every
#'   identified shock must carry at least one non-zero restriction at some
#'   horizon. A matrix with `horizons = 0` restricts the impact only.
#' @param n_id Number of identified shocks (defaults to `nrow(S)`). Columns of
#'   the rotation beyond `n_id` are left unrestricted and unlabelled.
#' @param method `"per_draw"` (default) or `"joint"`. With `"per_draw"`, up to
#'   `max_tries` rotations are tried for each posterior draw and the draw is
#'   kept with the first admissible one, or dropped if none is found: if `p_r`
#'   is the probability that one candidate satisfies the restrictions for draw
#'   `r`, the draw is kept with probability `1 - (1 - p_r)^max_tries`, close to
#'   one when `max_tries` is large, and the rotation is uniform within the
#'   identified set of each kept draw. With `"joint"`, a single rotation is
#'   drawn for each posterior draw and the draw is discarded if it fails, as in
#'   the replication code of Chan (2022): the draw is kept with probability
#'   `p_r`, so reduced-form draws are reweighted by the size of their
#'   identified set. Chan (2022, footnote 13) describes both implementations.
#'   Under `"joint"` the number of accepted draws is random and typically much
#'   smaller than `R`; `max_tries` is ignored.
#' @param horizons Non-negative integer. Sign restrictions are imposed on the
#'   impulse responses at horizons `0, 1, ..., horizons`; the default `0L`
#'   restricts the impact matrix only. Responses at later horizons are
#'   computed with [compute_irf()] from the reduced form of each draw, so the
#'   cost per candidate rotation grows with `horizons`, and draws whose
#'   identified set is empty cost `max_tries` candidates each.
#' @param max_tries Maximum number of `Q` candidates per posterior draw before
#'   moving on. Default `10000`. Draws for which no rotation
#'   is found are dropped from the output and listed in the `failed_draws`
#'   attribute. This is the intended behaviour when the identified set of a
#'   draw is empty, but it also removes draws whose identified set is small
#'   relative to `max_tries`. Check that `max(attr(x, "n_tries"))` is well
#'   below `max_tries`: if it is close to it, the limit is binding and
#'   `max_tries` should be increased.
#' @param verbose Logical; print an acceptance summary and, in interactive
#'   sessions, a progress bar (which `options(acpbvar.progress = FALSE)` turns
#'   off globally).
#' @param seed Optional integer seed passed to [set.seed()] before drawing the
#'   rotations, as in [post_sim()]. Default `NULL` leaves the random number
#'   generator as it is.
#'
#' @return A list of length equal to the number of accepted draws; each entry
#'   contains `draw_id`, `impact`, `Q`, `B_rf`, `Sigma_rf`.
#'   The result carries two attributes: `"n_tries"`, the number of `Q`
#'   candidates needed for each accepted draw, and `"failed_draws"`, the
#'   indices of the posterior draws dropped after `max_tries`.
#'
#' @examples
#' sim  <- simulate_var_example(n_obs = 120, seed = 1)
#' post <- post_sim(sim$Y, p = 1L, R = 100L)
#'
#' # Rows: identified shocks. Columns: variables (output, inflation, rate).
#' # +1 / -1 restrict the sign of the impact response, 0 leaves it free.
#' S <- rbind(supply   = c( 1, -1,  0),
#'            demand   = c( 1,  1,  0),
#'            monetary = c(-1, -1,  1))
#'
#' acc <- sign_restrict(post, S, max_tries = 500L, verbose = FALSE)
#' acc                                   # accepted draws, dropped draws
#' summary(acc)                          # rotations per accepted draw (compare
#'                                       # the max with max_tries) and the
#'                                       # identified impact responses
#' plot(acc)
#'
#' # Partial identification: two shocks, the third column is left free
#' S2  <- S[1:2, ]
#' acc2 <- sign_restrict(post, S2, max_tries = 500L, verbose = FALSE)
#'
#' # Same signs imposed on impact and on the next horizon (Uhlig 2005 uses
#' # several): more demanding, so more rotations are screened per draw
#' acc3 <- sign_restrict(post, S, horizons = 1L, max_tries = 1000L, verbose = FALSE)
#' summary(acc3)
#'
#' # Different signs at different horizons: one matrix per horizon
#' A <- array(0, c(3, 3, 3))
#' A[, , 1] <- S            # impact: full pattern
#' A[3, 3, 2] <- 1          # h = 1: interest rate still up after a monetary shock
#' A[1, 1, 3] <- 1          # h = 2: output still up after a supply shock
#' accA <- sign_restrict(post, A, horizons = 2L, max_tries = 2000L, verbose = FALSE)
#' @export
sign_restrict <- function(post, S, n_id = nrow(S), horizons = 0L,
                          method = c("per_draw", "joint"),
                          max_tries = 10000, verbose = TRUE, seed = NULL, mcmc){

    if (!missing(mcmc)) {
        warning("Argument `mcmc` is deprecated; use `post` instead.", call. = FALSE)
        if (missing(post)) post <- mcmc
    }
    method <- match.arg(method)

    check_post(post)
    check_count(horizons, "horizons", min = 0L)
    shock_names <- if (is.matrix(S)) rownames(S) else dimnames(S)[[1]]
    S <- check_S(S, post$spec$n, horizons)
    check_count(n_id, "n_id", min = 1L, max = nrow(S))
    check_count(max_tries, "max_tries", min = 1L)
    if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose))
        stop("`verbose` must be TRUE or FALSE.", call. = FALSE)
    if (!is.null(seed)) {
        check_count(seed, "seed", min = -.Machine$integer.max, max = .Machine$integer.max)
        set.seed(seed)
    }
    # joint accept-reject (Chan 2022, replication code): one rotation per posterior draw
    if (method == "joint") max_tries <- 1L

    R_tot <- post$spec$R
    n     <- post$spec$n
    p     <- post$spec$p

    n_flips <- expand.grid(rep(list(c(-1, 1)), n_id))
    flip_list <- lapply(seq_len(nrow(n_flips)), function(f){
        d <- rep(1L, n)
        d[seq_len(n_id)] <- as.integer(n_flips[f, ])
        d
    })
    # one sign matrix per horizon 0, ..., horizons (kept as matrices even if n_id = 1)
    S_h <- lapply(seq_len(horizons + 1), function(h) matrix(S[, , h], nrow = n_id))

    accepted  <- list()
    n_tries_v <- integer(0) # Q draws needed per accepted draw
    failed    <- integer(0)

    # progress bar only in interactive sessions, as in post_sim(); the summary below is printed whenever verbose = TRUE
    show_pb <- verbose && isTRUE(getOption("acpbvar.progress", getOption("mcmc.pb", TRUE))) && interactive()
    if (show_pb) {
        pb <- utils::txtProgressBar(min = 0, max = R_tot, style = 3)
        on.exit(close(pb))
    }

    for (s in seq_len(R_tot)) {
        # recover reduced form
        rf       <- recover_rf(post$samples$theta[[s]], post$samples$sigma2[s, ])
        Sigma_rf <- rf$Sigma_rf
        B_rf     <- rf$B_rf

        # Cholesky factor (P0)
        P0 <- t(chol(Sigma_rf))

        found <- FALSE

        # orthogonal Q (Theorem 9 RRWZ)
        for (i in seq_len(max_tries)) {
            X <- matrix(stats::rnorm(n * n), n, n)
            qrX <- qr(X)
            Q <- qr.Q(qrX)
            R_qr <- qr.R(qrX)
            d <- sign(diag(R_qr))
            d[d == 0] <- 1
            Q <- Q %*% diag(d)

            # impact matrix
            P <- P0 %*% Q

            # check all the 2^n sign flips
            for (f in seq_along(flip_list)) {
                impact_f <- P %*% diag(flip_list[[f]])

                # impact first; responses at later horizons only if impact passes
                ok <- check_sign(impact_f, S_h[[1]], n_id)
                if (ok && horizons > 0L) {
                    irf_f <- compute_irf(impact_f, B_rf, n, p, H = horizons)
                    for (h in seq_len(horizons)) {
                        if (!check_sign(irf_f[, h + 1, ], S_h[[h + 1]], n_id)) {
                            ok <- FALSE
                            break
                        }
                    }
                }
                if (ok) {
                    accepted[[length(accepted) + 1]] <- list(
                        draw_id  = s,
                        impact   = impact_f,
                        Q        = Q %*% diag(flip_list[[f]]),
                        B_rf     = B_rf,
                        Sigma_rf = Sigma_rf
                    )
                    n_tries_v <- c(n_tries_v, i)
                    found <- TRUE
                    break
                }
            }
            if (found) break
        }
        if (!found) failed <- c(failed, s)
        if (show_pb) utils::setTxtProgressBar(pb, s)
    }

    if (verbose) {
        # plain-words summary of the run
        n_acc <- length(accepted)
        if (show_pb) cat("\n")
        out_header("acpbvar sign restrictions", "sign_restrict()")
        if (method == "joint") {
            out_line("Accepted", sprintf("%d of %d posterior draws (%.1f%%), one candidate rotation per draw",
                                         n_acc, R_tot, 100 * n_acc / R_tot))
        } else {
            out_line("Accepted", sprintf("%d of %d posterior draws (%.1f%%)", n_acc, R_tot, 100 * n_acc / R_tot))
            if (n_acc > 0)
                out_line("Rotations", sprintf("tried per accepted draw: median %s, mean %.1f, max %d (limit %d)",
                                              format(stats::median(n_tries_v)), mean(n_tries_v),
                                              as.integer(max(n_tries_v)), as.integer(max_tries)))
            if (length(failed) > 0)
                out_line("Dropped", sprintf("%d draws with no admissible rotation within max_tries", length(failed)))
            if (n_acc > 0 && max(n_tries_v) > max_tries / 2)
                out_note("The most demanding draw used more than half of max_tries: consider increasing it.")
        }
        out_next("summary()", "plot()", "collect_irfs()")
    }

    if (method == "per_draw" && length(failed) > 0){
        warning(sprintf(paste0("%d of %d posterior draws dropped: no rotation found within max_tries = %d. ",
                               "If max(attr(., 'n_tries')) is close to max_tries, increase it."),
                        length(failed), R_tot, max_tries), call. = FALSE)
    }

    attr(accepted, "n_tries") <- n_tries_v
    attr(accepted, "failed_draws") <- failed
    attr(accepted, "method") <- method
    attr(accepted, "max_tries") <- max_tries
    attr(accepted, "R") <- R_tot
    attr(accepted, "var_names") <- post$spec$var_names
    attr(accepted, "shock_names") <- shock_names
    attr(accepted, "n_id") <- n_id
    attr(accepted, "S_impact") <- S_h[[1]]           # n_id x n signs imposed on impact
    class(accepted) <- "acpbvar_signs"
    accepted
}
