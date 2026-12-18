# Baseline Hazard Step-Function

The method computes the baseline hazard step-function in each interval
of the time-domain, using the estimated parameters \\\phi_k, \forall
k\\. By default it returns \\\exp(\hat\phi_k)\\.

## Usage

``` r
bas_hazard(object, normalize = FALSE)
```

## Arguments

- object:

  S3 object of class 'AdPaik' returned by the main model output, that
  contains all the information for the computation of the frailty
  standard deviation.

- normalize:

  Logical. Return a shape with unit integral over the fitted time domain
  instead of the fitted baseline hazard. Defaults to FALSE.

## Value

Numerical vector of length equal to the number of intervals of the
time-domain, with the value of the baseline hazard step-function.

## Details

With `normalize = TRUE`, the values are divided by their integral over
the fitted time domain, giving a shape with unit area rather than the
fitted hazard level. Values are computed from the fitted parameters,
including for older objects whose stored BaselineHazard component was
normalized.

For a fit produced by this version, `bas_hazard(object)` equals the
object's BaselineHazard component. When the stored component disagrees
with the fitted parameters, as in objects saved before baseline hazards
retained their fitted scale, the recomputed values are returned and a
warning reports the stale component.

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

bas_hazard(result)
#> [1] 0.070840231 0.009762025 0.005266476
bas_hazard(result, normalize = TRUE)
#> [1] 0.58754754 0.08096605 0.04368005
# }
```
