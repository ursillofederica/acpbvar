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
