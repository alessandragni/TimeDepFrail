# Posterior Frailty Estimates

Extracts empirical Bayes posterior means for the full frailty or either
component.

## Usage

``` r
post_frailty_est(object, flag_eps = FALSE, flag_alpha = FALSE)
```

## Arguments

- object:

  A fitted `AdPaik` object returned by
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).

- flag_eps:

  Logical. Select the interval-specific component \\\epsilon\_{jk}\\.

- flag_alpha:

  Logical. Select the common component \\\alpha_j\\.

## Value

Posterior means: a vector of length \\N\\ with `flag_alpha = TRUE`, or
an \\N\times L\\ matrix otherwise. Here \\N\\ is the number of clusters
and \\L\\ the number of intervals. Matrix rows correspond to
`object$ClusterCodes` and columns to intervals. With both flags `FALSE`,
returns posterior means of \\Z\_{jk}\\; with `flag_eps = TRUE`, returns
means of its interval-specific component.

## Details

The full mean is \\\hat Z\_{jk}=\hat\alpha_j+\hat\epsilon\_{jk}\\.
Values are on the fitted scale, without normalization by their maxima.
See
[`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md)
for the model and joint posterior calculation. Only one of `flag_eps`
and `flag_alpha` may be `TRUE`.

## See also

[`post_frailty_var()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_var.md),
[`post_frailty_confint()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_confint.md)

## Examples

``` r
# A small example: six degree courses and three time intervals, with a
# reduced search budget to keep it fast. The analysis in the paper uses all
# courses, ten intervals, the default n_extrarun and several starts.
data(data_dropout)
data_small <- subset(data_dropout,
                     group %in% c("CosA", "CosB", "CosC", "CosD", "CosE", "CosF"))
formula <- time_to_event ~ Gender + CFUP + cluster(group)
time_axis <- c(1.0, 2.3, 4.3, 6.0)
eps <- 1e-10
categories_range_min <- c(-8, -2, eps, eps, eps)
categories_range_max <- c(-eps, 0.5, 1 - eps, 1, 10)
# \donttest{
result <- AdPaikModel(formula, data_small, time_axis,
                      categories_range_min, categories_range_max, n_extrarun = 10)
#> Warning: Parameter standard errors and Wald intervals are conditional on parameters at or near an optimization boundary (parameter indices: 8, 9, 10). These parameters are treated as known and have NA standard errors; the reported uncertainty ignores their estimation.

post_frailty_est(result)
#>           [,1]      [,2]      [,3]
#> [1,] 0.2495156 1.0123624 1.0123638
#> [2,] 0.1066389 0.8951663 0.8951653
#> [3,] 0.2269639 1.0044185 1.0044174
#> [4,] 0.3987923 1.1133390 1.1133381
#> [5,] 0.1935355 0.9764049 0.9764063
#> [6,] 0.2289122 1.0084184 1.0084186
# }
```
