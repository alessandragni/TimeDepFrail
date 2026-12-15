# Print method for AdPaik objects

Prints the model structure and a table with all estimated parameters,
their standard errors and 95% confidence limits, followed by the
first-order optimality check. Parameters are labelled `phi_k`, the
regressor names, `mu1`, `nu` and `gamma_k`. Use
[`summary.AdPaik()`](https://alessandragni.github.io/TimeDepFrail/reference/summary.AdPaik.md)
for a compact overview.

## Usage

``` r
# S3 method for class 'AdPaik'
print(x, ...)
```

## Arguments

- x:

  An object of class `AdPaik`, returned by
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).

- ...:

  Additional arguments (not used).

## Value

Prints the fitted model and returns `x` invisibly.
