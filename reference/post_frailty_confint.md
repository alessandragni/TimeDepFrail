# Posterior Frailty Intervals

Computes marginal empirical Bayes intervals for the full frailty or
either component.

## Usage

``` r
post_frailty_confint(
  object,
  level = 0.95,
  flag_eps = FALSE,
  flag_alpha = FALSE
)
```

## Arguments

- object:

  A fitted `AdPaik` object returned by
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).

- level:

  Nominal posterior probability between zero and one. Defaults to 0.95.

- flag_eps:

  Logical. Select the interval-specific component \\\epsilon\_{jk}\\.

- flag_alpha:

  Logical. Select the common component \\\alpha_j\\.

## Value

A numeric matrix with two columns containing the lower and upper
interval limits, named by their quantile probabilities. With
`flag_alpha = TRUE`, there is one row per cluster. Otherwise, there is
one row per cluster and interval, with all clusters in the first
interval preceding those in the second, and so on. Rows are labeled by
cluster and, where applicable, interval.

## Details

Intervals are quantiles of 10,000 draws from the joint posterior
mixture, conditional on the data and fitted parameters. They exclude
parameter-estimation uncertainty and are not simultaneous intervals
across clusters or time. Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) before the call for
reproducibility. Only one component flag may be `TRUE`; with both
`FALSE`, intervals refer to \\Z\_{jk}\\. Older objects without
allocation information must be refitted with
[`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).
See that function for the model and posterior calculation.

## See also

[`post_frailty_est()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_est.md),
[`post_frailty_var()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_var.md)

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

post_frailty_confint(result)
#>                      2.5 %    97.5 %
#> CosA_Interval_1 0.25765092 0.4985715
#> CosB_Interval_1 0.08195632 0.2831495
#> CosC_Interval_1 0.18057268 0.5746046
#> CosD_Interval_1 0.42488181 0.7886833
#> CosE_Interval_1 0.17414387 0.4451352
#> CosF_Interval_1 0.21522019 0.5091103
#> CosA_Interval_2 0.82488961 1.1399988
#> CosB_Interval_2 0.75075948 0.9501793
#> CosC_Interval_2 0.84117846 1.2169801
#> CosD_Interval_2 0.88986804 1.3869694
#> CosE_Interval_2 0.83867738 1.1084239
#> CosF_Interval_2 0.87060908 1.1742577
#> CosA_Interval_3 0.82494557 1.1394080
#> CosB_Interval_3 0.75169852 0.9481415
#> CosC_Interval_3 0.83848520 1.2186651
#> CosD_Interval_3 0.89035626 1.3875565
#> CosE_Interval_3 0.83334526 1.1135212
#> CosF_Interval_3 0.86665547 1.1689500
# }
```
