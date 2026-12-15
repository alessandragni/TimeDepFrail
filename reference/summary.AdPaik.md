# Summary Method for AdPaik Objects

`summary` method for objects of class `"AdPaik"`. It collects the main
fit information: log-likelihood and AIC, the stopping status of the
algorithm, the agreement among multiple starts, the first-order
optimality check (projected gradient, parameters at a bound and relative
distance to the optimum), and the regression coefficients with their
standard errors.

## Usage

``` r
# S3 method for class 'AdPaik'
summary(object, ...)
```

## Arguments

- object:

  An object of class `"AdPaik"`, returned by
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).

- ...:

  Additional arguments (currently unused).

## Value

An object of class `"summary.AdPaik"`, a list with the elements printed
by
[`print.summary.AdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/print.summary.AdPaik.md):
`call`, `cluster`, `logLik`, `AIC`, `convergence`, `starts` (`NULL` for
a single start), `gradient_check`, `parameters_info`, `n_intervals`,
`n_regressors`, `regressors` (estimates with standard errors in
parentheses) and `se_note` (a note when standard errors are conditional
on parameters at a bound or unavailable, otherwise `NULL`).

## See also

[`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md),
[`print.AdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/print.AdPaik.md),
[`coef.AdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/coef.AdPaik.md),
[`confint.AdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/confint.AdPaik.md)
