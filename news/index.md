# Changelog

## TimeDepFrail 0.2.0

### Important changes for existing users

- Refit analyses performed with version 0.1.0. The marginal likelihood
  and posterior frailty calculations have been corrected, so estimates,
  likelihoods, standard errors, intervals, and survival predictions can
  change. Updating the package does not update previously saved fitted
  objects.
- Baseline hazards are now reported on their fitted scale. Use
  `bas_hazard(object, normalize = TRUE)` for the previous unit-integral
  shape. Revised posterior frailty intervals require a newly fitted
  object.

### Estimation and inference

- Evaluate the joint marginal likelihood with a log-scale convolution
  recursion, retaining the dependence induced by the common frailty
  across intervals.
- Compute posterior frailty means, variances, and component covariances
  from the joint allocation mixture. Posterior intervals use simulated
  mixture quantiles conditional on the fitted parameters; use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) for
  reproducibility.
- Compute parameter standard errors from the full observed information
  matrix. Parameters at search bounds receive no standard errors;
  inference for the remaining parameters is conditional on those
  boundary values. Unavailable information matrices produce a warning
  rather than standard errors.
- Add projected-gradient and relative-distance diagnostics to fitted
  objects and their printed summaries.
- Add boundary-flip searches and multi-start fitting through `n_starts`
  and `n_cores`, with reproducible seeds and a serial fallback on
  Windows.
- Tighten the default likelihood tolerance to `1e-8` and increase the
  default additional-run allowance to 150.

### Predictions and reliability

- Evaluate survival at requested times using partial exposure within
  intervals.
- Use consistent categorical contrasts during fitting and survival
  prediction.
- Add tests for likelihood and posterior calculations, parameter
  inference, optimization diagnostics, multiple starts, boundary flips,
  categorical covariates, and survival outputs.
- Correct example regression bounds and the documented return value of
  [`post_frailty_confint()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_confint.md).

### Input checks

- The `cluster()` term may appear anywhere on the right-hand side of the
  formula; previously it had to be the last term.
- Formulas without covariates, and covariates that are not column names
  of the data, now stop with an informative error before fitting.
- Search ranges that violate the model constraints (`mu1` outside (0,
  1), or non-positive minima for `nu` and `gamma`) now stop before
  fitting.
- [`plot_survivalAdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/plot_survivalAdPaik.md)
  no longer alters the user’s random number stream.

### Output and documentation

- [`print()`](https://rdrr.io/r/base/print.html) shows all estimates,
  standard errors and confidence limits in a single labelled table.
- [`plot_ll_1D()`](https://alessandragni.github.io/TimeDepFrail/reference/plot_ll_1D.md)
  is no longer exported; one-dimensional likelihood slices are plotted
  through `AdPaik_1D(flag_plot = TRUE)`.
- Add references to the help page of
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).
- Examples now fit the model on a subset of `data_dropout` with three
  intervals, so that each runs in a few seconds.
