# Plots Related to the the 'Adapted Paik et Al.' Model

Plots Related to the the 'Adapted Paik et Al.' Model

## Usage

``` r
# S3 method for class 'AdPaik'
plot(
  x,
  which = c(1, 2),
  captions = c("Plot 1: Baseline Hazard", "Plot 2: Posterior Frailty Estimate"),
  ...
)
```

## Arguments

- x:

  An object of class 'AdPaik'.

- which:

  A numeric vector indicating which plots to display. Choices: 1 =
  Baseline Hazard, 2 = Posterior Frailty Estimate.

- captions:

  A character vector with captions for each plot.

- ...:

  Additional arguments to be passed to other methods.

## Value

No return value. This function generates plots.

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

plot(result)


# }  
```
