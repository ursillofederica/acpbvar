# S3 classes and methods: the objects stay the documented list/array; the
# methods only read them. Small model so that the file runs in seconds.

sim  <- simulate_var_example(n_obs = 120, seed = 3)
post <- post_sim(sim$Y, p = 1L, R = 150L, var_names = sim$var_names, seed = 3)
S    <- rbind(supply = c(1, -1, 0), demand = c(1, 1, 0), monetary = c(-1, -1, 1))
acc  <- sign_restrict(post, S, max_tries = 500L, verbose = FALSE)
irfs <- collect_irfs(acc, n = 3L, p = 1L, H = 6L)

test_that("returned objects carry their class and remain the documented structures", {
    expect_s3_class(post, "acpbvar_post")
    expect_true(is.list(post) && all(c("samples", "spec", "dat") %in% names(post)))
    expect_s3_class(acc, "acpbvar_signs")
    expect_true(is.list(acc) && all(c("impact", "B_rf") %in% names(acc[[1]])))
    expect_s3_class(irfs, "acpbvar_irf")
    expect_equal(dim(irfs), c(3, 7, 3, length(acc)))
    expect_equal(dimnames(irfs)[[1]], sim$var_names)
    expect_equal(dimnames(irfs)[[3]], rownames(S))
    expect_equal(dimnames(irfs)[[2]], paste0("h", 0:6))
    # subsetting gives a plain array, as before
    expect_false(inherits(irfs[1, , 1, ], "acpbvar_irf"))
    expect_equal(dim(irfs[, , 1, ]), c(3, 7, length(acc)))
})

test_that("names are padded under partial identification", {
    acc2  <- sign_restrict(post, S[1:2, ], max_tries = 500L, verbose = FALSE)
    irfs2 <- collect_irfs(acc2, n = 3L, p = 1L, H = 2L)
    expect_equal(dimnames(irfs2)[[3]], c("supply", "demand", "Shock 3"))
})

test_that("print methods run and mention the key quantities", {
    expect_output(print(post), "3 variables, 1 lag,")
    expect_output(print(post), "kappa1")
    expect_output(print(acc), "Accepted")
    expect_output(print(acc), "of 150 posterior draws")
    expect_output(print(irfs), "3 variables x 7 horizons")
    expect_invisible(print(irfs))
})

test_that("summary returns the same quantiles as a manual computation", {
    s <- summary(irfs, vars = "output", shocks = "monetary", horizons = c(0, 3, 6))
    expect_s3_class(s, "summary.acpbvar_irf")
    manual <- apply(irfs[1, c(1, 4, 7), 3, ], 1, quantile, probs = c(0.05, 0.16, 0.5, 0.84, 0.95))
    expect_equal(unname(s$monetary$output), unname(manual))
    expect_equal(rownames(s$monetary$output), c("5%", "16%", "50%", "84%", "95%"))   # the bands of plot()
    s3 <- summary(irfs, vars = 1L, shocks = 3L, horizons = 0, probs = c(0.16, 0.5, 0.84))
    expect_equal(rownames(s3[[1]][[1]]), c("16%", "50%", "84%"))
    expect_equal(colnames(s$monetary$output), c("h0", "h3", "h6"))
    expect_output(print(s), "Response of output to monetary")
    # integer selection and default horizons
    s2 <- summary(irfs, vars = 2L, shocks = 1L)
    expect_equal(dim(s2$supply$inflation), c(5, 7))
    expect_error(summary(irfs, horizons = 9), "between 0 and 6")
    expect_error(summary(irfs, vars = "price"), "not found")
})

test_that("plot method and plot_irfs selection and overlay run without error", {
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    expect_invisible(plot(irfs))
    expect_invisible(plot(irfs, shocks = "monetary", mfrow = c(1, 3), col_band = "grey85"))
    expect_invisible(plot_irfs(irfs, vars = c(1, 3), shocks = 2:3))
    # 4-d reference: true responses as a one-draw array
    irf_true <- compute_irf(sim$impact_true, cbind(sim$intercept_true, sim$B_true), 3L, 1L, 6L)
    expect_invisible(plot(irfs, ref = array(irf_true, c(dim(irf_true), 1))))
    # 3-d reference with a single shock
    expect_invisible(plot(irfs, shocks = 1, ref = irfs[, , 1, ]))
    expect_error(plot(irfs, ref = irfs[, , 1, ]), "single shock")
    expect_error(plot(irfs, vars = 7), "between 1 and 3")
    expect_error(plot(irfs, probs = c(0.9, 0.1)), "increasing")
})

test_that("print of impulse responses counts horizons 0..H as H + 1", {
    out <- capture.output(print(irfs))
    expect_true(any(grepl("x 7 horizons (0..6)", out, fixed = TRUE)))
})

test_that("every class has print and summary, and summaries print", {
    dat <- build_yX(sim$Y, p = 1L)
    s2  <- build_s2(dat$y_list)
    h   <- optim_hyper(dat$y_list, dat$X_list, p = 1L, s2 = s2$s2)
    objs <- list(dat = dat, s2 = s2, h = h, post = post, acc = acc, irfs = irfs)
    cls  <- c("acpbvar_data", "acpbvar_s2", "acpbvar_hyper", "acpbvar_post", "acpbvar_signs", "acpbvar_irf")
    for (i in seq_along(objs)) {
        expect_s3_class(objs[[i]], cls[i])
        m <- format(methods(class = cls[i]))
        expect_true(all(c("print", "summary") %in% m), info = cls[i])
        expect_invisible(print(objs[[i]]))
        out <- capture.output(print(summary(objs[[i]])))
        expect_true(length(out) > 2, info = cls[i])
        expect_false(any(grepl("\033[", out, fixed = TRUE)), info = cls[i])   # no colour codes outside a terminal
    }
    # the lists keep their documented elements
    expect_true(all(c("y_list", "X_list", "n", "p", "TT") %in% names(dat)))
    expect_true(all(c("s2", "S") %in% names(s2)))
    expect_true(all(c("kappa1", "kappa2", "log_ml", "convergence") %in% names(h)))
})

test_that("build_s2 and optim_hyper accept the objects of the previous steps whole", {
    dat <- build_yX(sim$Y, p = 2L)
    s2_old <- build_s2(dat$y_list)
    s2_new <- build_s2(dat)
    expect_identical(s2_new, s2_old)
    h_old <- optim_hyper(dat$y_list, dat$X_list, p = 2L, s2 = s2_old$s2)
    expect_identical(optim_hyper(dat, s2_new), h_old)
    expect_identical(optim_hyper(dat, s2 = s2_new), h_old)
    expect_identical(optim_hyper(dat, s2_new$s2, p = 2L), h_old)
    expect_identical(optim_hyper(dat$y_list, dat$X_list, p = 2L, s2 = s2_new), h_old)
    expect_equal(optim_hyper(dat, s2_new, elicit = "reduced")$elicit, "reduced")
    expect_error(optim_hyper(dat, s2_new, p = 1L), "does not match the lag order")
    expect_error(optim_hyper(dat), "`s2` is missing")
    expect_error(optim_hyper(dat, dat$X_list, s2 = s2_new), "give `s2` only")
})

test_that("summary of the accepted draws reports the identified impact quantiles", {
    s <- summary(acc)
    imp <- simplify2array(lapply(acc, `[[`, "impact"))
    expect_equal(unname(s$impact[, 1, 3]), unname(quantile(imp[1, 3, ], c(0.05, 0.5, 0.95))))
    expect_output(print(s), "Impact responses")
    expect_error(summary(acc, probs = c(0.5, 0.05, 0.95)), "increasing")
})

test_that("summary of the posterior reports the structural error variances", {
    s <- summary(post)
    expect_equal(unname(s$sigma2[, "mean"]), unname(colMeans(post$samples$sigma2)))
    expect_output(print(s), "Variances of the structural errors")
})

test_that("plot layouts, bands and legend options run and restore the graphics state", {
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    op <- graphics::par("mfrow", "mar", "oma")
    expect_invisible(plot(irfs, layout = "matrix"))
    expect_invisible(plot(irfs, layout = "row"))
    expect_invisible(plot(irfs, shocks = "monetary"))                    # auto: one shock, one row
    expect_invisible(plot(irfs, bands = c(0.5, 0.68, 0.9), legend = FALSE))
    expect_invisible(plot(irfs, probs = c(0.16, 0.84)))                  # 0.2.0 single band
    expect_invisible(plot(irfs, shocks = 3, ref = irfs[, , 3, 1:10], ref_label = "other draws"))
    expect_invisible(plot(irfs, vars = 1:2, layout = "row", ncol = 1, ylab = "percent"))
    expect_identical(graphics::par("mfrow", "mar", "oma"), op)
    expect_error(plot(irfs, bands = c(0.9, 0.68)), "increasing")
    expect_error(plot(irfs, bands = 1), "increasing")
    expect_error(plot(irfs, layout = "grid"), "should be one of")
    expect_error(plot(irfs, legend = NA), "`legend`")
})

test_that("hyper() returns the Empirical Bayes hyperparameters of the fit", {
    h <- hyper(post)
    expect_s3_class(h, "acpbvar_hyper")
    expect_equal(h$kappa1, unname(post$spec$kappa["kappa1"]))
    expect_equal(h$log_ml, post$spec$log_ml)
    expect_output(print(h), "kappa1")
})

test_that("as.data.frame() on impulse responses matches the array", {
    df <- as.data.frame(irfs)
    a  <- unclass(irfs)
    d  <- dim(a)
    expect_equal(nrow(df), d[1] * d[2] * d[3])
    expect_named(df, c("variable", "shock", "horizon", "mean", "q5", "q16", "q50", "q84", "q95"))
    r <- df[df$variable == dimnames(a)[[1]][2] & df$shock == dimnames(a)[[3]][3] & df$horizon == 4, ]
    expect_equal(r$mean, mean(a[2, 5, 3, ]))
    expect_equal(r$q16, unname(quantile(a[2, 5, 3, ], 0.16)))
    expect_equal(levels(df$shock), dimnames(a)[[3]])
    dm <- as.data.frame(irfs, shocks = "monetary", vars = 1, probs = 0.5)
    expect_equal(nrow(dm), d[2]); expect_named(dm, c("variable", "shock", "horizon", "mean", "q50"))
    dd <- as.data.frame(irfs, draws = TRUE)
    expect_equal(nrow(dd), length(a))
    s <- dd[dd$variable == dimnames(a)[[1]][3] & dd$shock == dimnames(a)[[3]][1] & dd$horizon == 2 & dd$draw == 7, ]
    expect_equal(s$value, a[3, 3, 1, 7])
    expect_error(as.data.frame(irfs, probs = c(0.9, 0.1)), "increasing")
})

test_that("cumulative responses are running sums over horizons, draw by draw", {
    ic <- collect_irfs(acc, H = 6L, cumulative = TRUE)
    i0 <- collect_irfs(acc, H = 6L)
    expect_equal(dim(ic), dim(i0)); expect_equal(dimnames(ic), dimnames(i0))
    expect_s3_class(ic, "acpbvar_irf")
    expect_equal(unclass(ic)[, 1, , ], unclass(i0)[, 1, , ])
    expect_equal(unclass(ic)[2, 5, 3, 7], sum(unclass(i0)[2, 1:5, 3, 7]))
    d <- unclass(ic)[, -1, , , drop = FALSE] - unclass(ic)[, -7, , , drop = FALSE]
    expect_equal(d, unclass(i0)[, -1, , , drop = FALSE], ignore_attr = TRUE)
    expect_equal(attr(ic, "cumulative"), attr(acc, "var_names"))
    expect_length(attr(i0, "cumulative"), 0)

    vn <- attr(acc, "var_names")
    ip <- collect_irfs(acc, H = 6L, cumulative = vn[1:2])
    expect_equal(unclass(ip)[3, , , ], unclass(i0)[3, , , ])            # level variable untouched
    expect_equal(unclass(ip)[1, , , ], unclass(ic)[1, , , ])
    expect_equal(attr(collect_irfs(acc, H = 6L, cumulative = 2), "cumulative"), vn[2])
    expect_equal(unclass(collect_irfs(acc, H = 0L, cumulative = TRUE)), unclass(collect_irfs(acc, H = 0L)),
                 ignore_attr = TRUE)

    expect_output(print(ip), "Cumulated")
    expect_output(print(summary(ip, vars = 1, shocks = 1, horizons = 0:2)), "Cumulative response of")
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    expect_invisible(plot(ip))
    expect_error(collect_irfs(acc, H = 6L, cumulative = NA), "`cumulative`")
    expect_error(collect_irfs(acc, H = 6L, cumulative = "gdp"), "not found")
})

test_that("plot of the accepted draws runs, selects and restores the graphics state", {
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    op <- graphics::par("mfrow", "mar", "oma")
    expect_invisible(plot(acc))
    expect_invisible(plot(acc, shocks = "monetary", vars = 1:2, probs = c(0.16, 0.84), breaks = 10))
    expect_identical(graphics::par("mfrow", "mar", "oma"), op)
    expect_equal(attr(acc, "n_id"), 3L)
    expect_equal(dim(attr(acc, "S_impact")), c(3L, 3L))
    expect_error(plot(acc, probs = c(0.9, 0.1)), "increasing")
    expect_error(plot(acc, shocks = "fiscal"), "not found")
})

test_that("printed tables fit the console width, wide ones continue in column blocks", {
    irfs12 <- collect_irfs(acc, H = 12L)
    op <- options(width = 80L); on.exit(options(op), add = TRUE)
    for (w in c(70L, 40L)) {
        options(width = w)
        out <- c(capture.output(summary(acc)),
                 capture.output(summary(irfs12, vars = "output", shocks = "monetary")),
                 capture.output(summary(post)),
                 capture.output(print(build_s2(build_yX(sim$Y, p = 1L)))))
        expect_true(all(nchar(out) <= w), info = paste("width", w))
    }
    options(width = 70L)
    out <- capture.output(summary(irfs12, vars = "output", shocks = "monetary"))
    expect_length(grep("^ +h[0-9]+ ", out), 2L)                  # horizons 0..12 in two blocks
    expect_true(all(paste0("h", 0:12) %in% unlist(strsplit(trimws(out[grep("^ +h[0-9]+ ", out)]), " +"))))
    s <- capture.output(summary(acc))
    expect_true(all(c("supply", "demand", "monetary") %in% unlist(strsplit(trimws(s), " +"))))
})
