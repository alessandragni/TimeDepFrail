# Plot of Conditional Survival Function

Plots the conditional survival function based on the 'Adapted Paik et
al.' model's estimated coefficients and frailty effects, for each unit
at the endpoints of the time intervals.

## Usage

``` r
plot_survivalAdPaik(
  result,
  lwd = 1,
  xlim = c(min(result$TimeDomain), max(result$TimeDomain)),
  ylim = c(0, 1),
  xlab = "Time",
  ylab = "Values",
  main = "Conditional Survival",
  cex = 0.2,
  cexlegend = 0.8
)
```

## Arguments

- result:

  S3 object of class 'AdPaik' containing model results.

- lwd:

  The line width of the plot. Default is 1.

- xlim:

  A numeric vector specifying the range for the x-axis (intervals).
  Default is min-max value of the time domain.

- ylim:

  A numeric vector specifying the range for the y-axis (intervals).
  Default is the range 0-1.

- xlab, ylab:

  String giving the x and y axis name. Default values are 'Time' and
  'Values'.

- main:

  Title of the plot. Default title is 'Survival'.

- cex:

  Dimension of the points used for plotting the estimates. Defaults to
  0.2.

- cexlegend:

  Dimension of the text used for the legend. Defaults to 0.9.

## Value

The plot of the conditional survival function.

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

plot_survivalAdPaik(result)

 # } 
```
