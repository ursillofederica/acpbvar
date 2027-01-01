# acpbvar (development version)

* The posterior object is now called `post` throughout: the first argument of
  `sign_restrict()` is `post` (formerly `mcmc`, a name left over from an early
  version that sampled the hyperparameters by Metropolis-Hastings; the posterior
  is simulated exactly). `sign_restrict(mcmc = ...)` still works, with a
  deprecation warning.
* `post_sim()` gains `verbose`, as in `sign_restrict()`; the progress bar can
  also be turned off globally with `options(acpbvar.progress = FALSE)` (the old
  option `mcmc.pb` is still read).
* `collect_irfs()` and `compute_irf()` read the number of variables and the lag
  order from the draws, and `n` and `p`, if given, are checked against them.
  The horizon is now the second argument of `collect_irfs()`:
  `collect_irfs(accepted, 12)` is enough. Calls that pass `n` and `p` by
  position, as in 0.2.0 (`collect_irfs(accepted, 3, 2, 12)`), must now name
  them; calls with named arguments are unaffected.
* `build_s2()` and `optim_hyper()` accept the objects of the previous steps
  whole: `s2 <- build_s2(dat)` and `optim_hyper(dat, s2)`, with the lag
  order read from `dat`. The 0.2.0 calls with `dat$y_list`, `dat$X_list`
  and `s2$s2` still work.
* Every object returned to the user now has a class with `print()` and
  `summary()` methods: `build_yX()` returns an `"acpbvar_data"`, `build_s2()`
  an `"acpbvar_s2"`, `optim_hyper()` an `"acpbvar_hyper"` (the lists keep
  their documented elements, plus the settings used). New `summary()` methods
  for the posterior (specification, hyperparameters, posterior of the
  structural error variances) and for the accepted draws (acceptance and the
  identified impact responses, posterior median and band).
* `summary()` on impulse responses reports by default the quantiles
  `c(0.05, 0.16, 0.5, 0.84, 0.95)`, the median and the bounds of the 68% and
  90% bands that `plot()` draws (formerly `c(0.16, 0.5, 0.84)`; pass `probs`
  for the 0.2.0 output).
* Impulse-response figures redrawn: nested 68% and 90% credible bands by
  default (`bands =`), light grid, horizon axis label, legend below the
  panels. `layout = "matrix"` puts shocks in columns and variables in rows
  with labels on the margins; `layout = "row"` draws one row of panels per
  shock; the default `"auto"` uses the matrix with several shocks and a row
  with one. The overlay `ref` gets its own legend entry (`ref_label`).
  `plot()` is the main interface; `plot_irfs()` remains, with the same
  arguments, and the 0.2.0 arguments `probs` (a single band) and `mfrow`
  still work.
* New `coef()` method for the posterior: posterior mean or median of the
  reduced-form coefficients (`const`, `<var>.l1`, ...), or of the structural
  A-form (`form = "structural"`, a list with `A` and `B`). `summary()` on the
  posterior now tabulates the reduced-form coefficients equation by equation
  (`equations =`), with an asterisk where the 90% credible interval excludes
  zero.
* New `fitted()`, `residuals()` and `nobs()` methods for the posterior: fitted values
  and residuals of the reduced form, or structural residuals of the A-form
  (`form = "structural"`), at the posterior mean or median; the first `p`
  observations are excluded.
* `collect_irfs()` gains `cumulative`: `TRUE` cumulates the responses of
  all variables over the horizons, draw by draw (responses of the levels
  for variables in differences); names or indices cumulate only some
  variables. `print()`, `summary()` and `plot()` mark the cumulated ones.
* New `plot()` method for the accepted draws: posterior distribution of the
  impact responses to the identified shocks, with median, credible interval
  and the imposed signs. `sign_restrict()` now also stores `n_id` and the
  impact sign restrictions as attributes.
* New `plot()` method for the posterior: contour plot of the log marginal
  likelihood around the Empirical Bayes hyperparameters and profiles of
  `kappa1` and `kappa2`, relative to the optimum, with a warning if the grid
  finds a higher value than the optimiser. Where the maximum over the other
  hyperparameter lies on the edge of the grid, the profile is only a lower
  bound: those stretches are drawn dashed and returned in `at_edge`. The
  number of grid points is set by `n_grid`.
* `post_sim()` and `build_yX()` accept a data frame with numeric columns or
  a multivariate time series, besides a matrix; variable names default to
  the column names of `Y`. `fitted()` and `residuals()` return a time series
  starting `p` periods after `Y`, or keep the row names (for example dates).
* `sign_restrict()` gains `seed`, as in `post_sim()`; its `verbose` summary
  is written in plain words (accepted draws, rotations tried per accepted
  draw against the limit, dropped draws, a note when `max_tries` is close to
  binding).
* Fixed: the `verbose` summary of `sign_restrict()` stopped with an error
  when the median number of rotations per accepted draw was not an integer.
* New `hyper()` extracts the Empirical Bayes hyperparameters of a fit (the
  same `"acpbvar_hyper"` object returned by `optim_hyper()`), and
  `as.data.frame()` turns impulse responses into a long data frame with the
  posterior mean and quantiles by variable, shock and horizon, or every draw
  with `draws = TRUE`.
* New `as.data.frame()` for the posterior: the VAR coefficients in long
  format by equation and regressor, in reduced form or in the structural
  A-form (`form =`), with the posterior mean and quantiles or every draw
  with `draws = TRUE`, from which any function of the coefficients can be
  computed.
* Console output restyled with a common layout (header, aligned fields and
  tables, a hint on the next step), using the cli package (new dependency).
  Tables wider than the console (`getOption("width")`) continue in blocks
  of columns, as `print()` does for a matrix.
* `print()` on impulse responses counted the horizons `0, ..., H` as `H`
  instead of `H + 1`; fixed.
* `sign_restrict(verbose = TRUE)` showed its progress bar also in
  non-interactive runs (scripts, R Markdown), where it printed hundreds of
  lines; the bar now appears only in interactive sessions, as in
  `post_sim()`, and the acceptance summary is printed as before.
* Argument names follow one style: `build_s2(ar_lags = )` (formerly
  `ar.lags`) and `simulate_var_example(n_obs = )` (formerly `T`, which is also
  the shorthand for `TRUE` in R); the old names still work, with a deprecation
  warning.

# acpbvar 0.2.0

* S3 classes with methods: `post_sim()` returns an `"acpbvar_post"`,
  `sign_restrict()` an `"acpbvar_signs"`, `collect_irfs()` an `"acpbvar_irf"`,
  each with a `print()` method; `summary()` on impulse responses gives the
  quantiles by horizon for selected variables and shocks; `plot()` on impulse
  responses selects panels. The objects remain the documented lists and
  arrays, so existing code is unaffected; subsetting an `"acpbvar_irf"` with
  `[` returns a plain array.
* `collect_irfs()` carries variable names (from `post_sim()`) and shock names
  (from the rows of `S`) as dimnames.
* `plot_irfs()` gains `vars` and `shocks` to select panels, `ref` to overlay
  a second set of responses (dashed median, dotted band), `xlab` and `mfrow`;
  with a single shock the panel titles are the variable names.
* `simulate_var_example()`: the impact matrix is recentred so that the true
  responses are typical elements of the sign-identified set (same signs and
  persistence as before).
* Uhlig vignette: the third series is the commodity price index of Uhlig
  (2005), not the CPI (the `monetary` help page of bsvarSIGNs mislabels it);
  the sample ends in November 2007.

# acpbvar 0.1.0

* New vignette on real data: the monetary policy shock of Uhlig (2005) on
  the `monetary` data shipped by bsvarSIGNs (in Suggests), with a comparison
  of impulse responses and timings against bsvarSIGNs.
* `sign_restrict()` gains `method = c("per_draw", "joint")`: the joint
  accept-reject of Chan's replication code (one rotation per posterior draw)
  is available next to the default per-draw search.
* `build_s2()` computes the AR(4) residual variances by OLS (mean of squared
  residuals), as in Chan's `get_resid_var.m`, instead of `stats::arima()`.
* `compute_irf()` uses the VMA recursion instead of companion-matrix powers
  (identical output, much faster for large `n * p`).
* `sign_restrict()` gains `horizons`: sign restrictions can be imposed on
  the impulse responses at horizons `0, ..., horizons`, with the same matrix
  at every horizon or a 3-d array with one sign matrix per horizon.

Initial release (package formerly named `samplerChan`).

* Bayesian structural VAR in the A-form of Chan (2022), with the asymmetric
  conjugate (Minnesota-type) prior; own-lag and cross-lag tightness chosen by
  Empirical Bayes on the closed-form marginal likelihood.
* Exact equation-by-equation posterior simulation (independent
  Normal-Inverse-Gamma draws), analytical recovery of the reduced form.
* Sign-restriction identification on the impact matrix following
  Rubio-Ramirez, Waggoner and Zha (2010); impulse responses with posterior
  bands.

Fixes relative to the development version of May 2026:

* `check_sign()` now checks every variable under partial identification
  (it previously looped over the number of shocks), and `sign_restrict()`
  defaults `n_id` to `nrow(S)`.
* `sign_restrict()` records the posterior draws for which no rotation was
  found within `max_tries` (attribute `failed_draws`) and warns when any.
* `optim_hyper()` no longer imposes a discontinuous `kappa < 1` penalty;
  `post_sim()` stores the optimiser convergence code in `spec$convergence`
  and warns on non-convergence.
* Added testthat regression tests and a DGP recovery test.
* All exported functions validate their arguments and stop with an
  informative message (`R/validate.R`).
* Posterior quantities (Cholesky factor of the precision, posterior mean,
  inverse-gamma parameters) are computed once per equation; each draw is then
  one `rgamma()` and one triangular solve. Same draws for the same seed,
  roughly 200x faster for 50 variables and 4 lags.
