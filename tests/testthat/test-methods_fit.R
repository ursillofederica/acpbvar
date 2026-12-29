sim  <- simulate_var_example(n_obs = 150, seed = 3)
post <- post_sim(sim$Y, p = 2L, R = 40L, var_names = sim$var_names, seed = 1, verbose = FALSE)

test_that("rf_draws stacks recover_rf over all draws", {
    d <- rf_draws(post)
    n <- post$spec$n; k <- 1 + n * post$spec$p; R <- post$spec$R
    expect_named(d, c("A", "B_rf", "B_struct"))
    expect_equal(dim(d$A), c(n, n, R))
    expect_equal(dim(d$B_rf), c(n, k, R))
    expect_equal(dim(d$B_struct), c(n, k, R))
    rf5 <- recover_rf(post$samples$theta[[5]], post$samples$sigma2[5, ])
    expect_identical(d$A[, , 5], rf5$A)
    expect_identical(d$B_rf[, , 5], rf5$B_rf)
    expect_identical(d$B_struct[, , 5], rf5$B_struct)
    expect_false(anyNA(d$B_rf))
    expect_error(rf_draws(list()), "post_sim")
})

test_that("coef returns the posterior summary of the reduced and structural coefficients", {
    d  <- rf_draws(post)
    cf <- coef(post)
    expect_equal(dim(cf), c(3, 7))
    expect_equal(rownames(cf), sim$var_names)
    expect_equal(colnames(cf), c("const", paste0(sim$var_names, ".l1"), paste0(sim$var_names, ".l2")))
    expect_equal(unname(cf), apply(d$B_rf, c(1, 2), mean))
    expect_equal(unname(coef(post, stat = "median")), apply(d$B_rf, c(1, 2), median))
    st <- coef(post, form = "structural")
    expect_named(st, c("A", "B"))
    expect_equal(diag(st$A), setNames(rep(1, 3), sim$var_names))
    expect_true(all(st$A[upper.tri(st$A)] == 0))
    expect_equal(unname(st$B), apply(d$B_struct, c(1, 2), mean))
    expect_error(coef(post, stat = "mode"), "should be one of")
    expect_error(coef(post, form = "A"), "should be one of")
})

test_that("coef recovers the coefficients of the simulated process", {
    s  <- simulate_var_example(n_obs = 2000, seed = 11)
    pp <- post_sim(s$Y, p = 1L, R = 200L, seed = 2, verbose = FALSE)
    expect_lt(max(abs(coef(pp) - cbind(s$intercept_true, s$B_true))), 0.1)
})

test_that("summary of the posterior tabulates the reduced-form coefficients with the asterisk", {
    s <- summary(post)
    expect_named(s$coefficients, sim$var_names)
    expect_equal(s$coefficients$inflation[, "mean"], coef(post)["inflation", ])
    expect_equal(unname(s$coefficients$output[, "50%"]), unname(coef(post, stat = "median")["output", ]))
    s1 <- summary(post, equations = "interest_rate")
    expect_named(s1$coefficients, "interest_rate")
    out <- capture.output(print(s1))
    expect_true(any(grepl("Equation: interest_rate", out)))
    m <- s1$coefficients$interest_rate
    n_star <- sum(m[, "5%"] > 0 | m[, "95%"] < 0)
    expect_equal(sum(grepl("\\*$", out)), n_star)
    expect_error(summary(post, probs = c(0.05, 0.95)), "three increasing")
    expect_error(summary(post, equations = "gdp"), "not found")
})

test_that("fitted and residuals add up to the data, for the mean and the median", {
    Y_eff <- unname(sim$Y[-(1:2), ])
    for (st in c("mean", "median")) {
        f <- fitted(post, stat = st); u <- residuals(post, stat = st)
        expect_equal(dim(f), c(nrow(sim$Y) - 2, 3))
        expect_equal(colnames(u), sim$var_names)
        expect_equal(unname(f + u), Y_eff)
    }
    expect_equal(resid(post), residuals(post))
})

test_that("the mean branch equals the average over draws (linearity)", {
    d <- rf_draws(post)
    X <- post$dat$X_list[[1]]; Y_eff <- do.call(cbind, post$dat$y_list)
    e_draws <- sapply(seq_len(post$spec$R), function(r)
        Y_eff %*% t(d$A[, , r]) - X %*% t(d$B_struct[, , r]), simplify = "array")
    expect_equal(unname(residuals(post, form = "structural")), apply(e_draws, c(1, 2), mean))
    f_draws <- sapply(seq_len(post$spec$R), function(r) X %*% t(d$B_rf[, , r]), simplify = "array")
    expect_equal(unname(fitted(post)), apply(f_draws, c(1, 2), mean))
})

test_that("structural residuals are close to uncorrelated, with variances near sigma2", {
    s  <- simulate_var_example(n_obs = 1000, seed = 5)
    pp <- post_sim(s$Y, p = 1L, R = 100L, seed = 3, verbose = FALSE)
    e  <- residuals(pp, form = "structural")
    cr <- cor(e)
    expect_lt(max(abs(cr[upper.tri(cr)])), 0.1)
    expect_equal(unname(apply(e, 2, var)), unname(colMeans(pp$samples$sigma2)), tolerance = 0.1)
    expect_error(residuals(pp, form = "A"), "should be one of")
    expect_error(fitted(pp, stat = "mode"), "should be one of")
})

test_that("nobs is the effective sample size", {
    expect_equal(nobs(post), nrow(sim$Y) - 2L)
    expect_equal(nobs(post), nrow(residuals(post)))
})

test_that("plot of the posterior draws the marginal likelihood surface and profiles", {
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    op <- graphics::par("mfrow", "mar")
    r  <- plot(post, n = 11, span = 1)
    expect_identical(graphics::par("mfrow", "mar"), op)
    expect_equal(dim(r$log_ml), c(11, 11))
    expect_equal(r$log_ml[6, 6], post$spec$log_ml)                 # optimum at the centre of the grid
    expect_equal(r$relative[6, 6], 0)
    expect_lte(max(r$relative), 1e-5)                               # no grid point above the optimum
    expect_equal(r$profile$kappa1, apply(r$relative, 1, max))
    expect_equal(r$grid$kappa1[6], unname(post$spec$kappa["kappa1"]))
    expect_equal(r$log_ml[2, 9], log_mlik_asym(post$dat$y_list, post$dat$X_list, 2L, post$spec$s2,
                                               r$grid$kappa1[2], r$grid$kappa2[9], post$spec$kappa3,
                                               post$spec$unit_root_mean, post$spec$elicit))
    expect_warning(plot(post, n = 5, span = 0.01), NA)
    expect_error(plot(post, n = 4), "odd integer")
    expect_error(plot(post, span = 0), "positive")
})

test_that("sufficient statistics leave the marginal likelihood unchanged", {
    old_lml <- function(y_list, X_list, prior) {          # the computation before suff_stats, from the raw data
        tot <- 0
        for (i in seq_along(y_list)) {
            y <- y_list[[i]]; X <- X_list[[i]]; TT <- nrow(X)
            Vinv <- 1 / prior$V[[i]]; m <- prior$m[[i]]
            K <- crossprod(X) + diag(Vinv); UK <- chol(K)
            th <- backsolve(UK, forwardsolve(t(UK), Vinv * m + drop(crossprod(X, y))))
            S_hat <- prior$S[i] + 0.5 * (drop(crossprod(y)) + sum(m * Vinv * m) - drop(crossprod(th, K %*% th)))
            nu_post <- prior$nu[i] + TT / 2
            tot <- tot - 0.5 * TT * log(2 * pi) + 0.5 * sum(log(Vinv)) - sum(log(diag(UK))) +
                lgamma(nu_post) - lgamma(prior$nu[i]) + prior$nu[i] * log(prior$S[i]) - nu_post * log(S_hat)
        }
        tot
    }
    d <- post$dat; s2 <- post$spec$s2
    for (el in c("structural", "reduced")) for (urm in c(FALSE, TRUE)) {
        pr <- build_prior_asym(d$y_list, 2L, s2, 0.3, 0.07, 100, urm, elicit = el)
        new <- log_mlik_asym(d$y_list, d$X_list, 2L, s2, 0.3, 0.07, 100, urm, elicit = el)
        expect_equal(new, old_lml(d$y_list, d$X_list, pr), tolerance = 1e-12)
        expect_identical(new, log_mlik_asym(d$y_list, d$X_list, 2L, s2, 0.3, 0.07, 100, urm, elicit = el,
                                            suff = suff_stats(d$y_list, d$X_list)))
    }
})

test_that("data frame and ts input give the same fit and keep names and dates", {
    Y  <- sim$Y
    pm <- post_sim(Y, p = 2L, R = 10L, seed = 4, verbose = FALSE)
    expect_equal(pm$spec$var_names, colnames(Y))                     # names from the columns by default
    df <- as.data.frame(Y); rownames(df) <- format(seq(as.Date("2000-01-01"), by = "month", length.out = nrow(Y)))
    pd <- post_sim(df, p = 2L, R = 10L, seed = 4, verbose = FALSE)
    expect_equal(pd$samples, pm$samples)
    expect_equal(rownames(residuals(pd)), utils::tail(rownames(df), nrow(Y) - 2))
    yt <- stats::ts(Y, start = c(2000, 1), frequency = 12)
    pt <- post_sim(yt, p = 2L, R = 10L, seed = 4, verbose = FALSE)
    expect_equal(pt$samples, pm$samples)
    u <- residuals(pt)
    expect_true(stats::is.ts(u))
    expect_equal(stats::start(u), c(2000, 3))
    expect_equal(unclass(yt - fitted(pt) - u)[, 1], rep(0, nrow(Y) - 2), ignore_attr = TRUE)  # aligned by date
    expect_null(rownames(residuals(pm)))
    expect_equal(build_yX(yt, 2L)$X_list, build_yX(Y, 2L)$X_list)
})
