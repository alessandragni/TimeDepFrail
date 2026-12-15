# Plot the Baseline Hazard Step-Function

This function plots the baseline hazard step-function based on the
estimated parameters from the Adapted Paik et al.'s model.

## Usage

``` r
plot_bas_hazard(
  result,
  xlim = c(min(result$TimeDomain), max(result$TimeDomain)),
  ylim = NULL,
  xlab = "Time",
  ylab = "Values",
  main = "Baseline hazard step-function",
  color = "black",
  pch = 21,
  bg = "black",
  cex_points = 0.7,
  normalize = FALSE
)
```

## Arguments

- result:

  S3 object of class 'AdPaik', returned by the method call
  'AdPaikModel(...)'.

- xlim:

  A numeric vector specifying the x-axis limits. Default is set to the
  interval min-max of the time-domain.

- ylim:

  A numeric vector specifying the y-axis limits. If NULL, use 0 to the
  maximum of the plotted values, after optional normalization.

- xlab, ylab:

  String giving the x and y axis name. Default values are 'x' and 'y'.

- main:

  Title of the plot. Default title is 'Baseline hazard step-function'.

- color:

  Color used for plotting the horizontal segments of the step-function.
  Default one is 'black'.

- pch:

  Symbol for marking the boundaries of each segment. Default is a dot
  (value 21).

- bg:

  Color for the boundary symbols. Default matches the plot color
  ('black').

- cex_points:

  Size of the boundary symbols. Default is 0.7.

- normalize:

  Logical. Plot a shape with unit integral over the fitted time domain
  instead of the fitted baseline hazard. Defaults to FALSE.

## Value

Draws the baseline hazard step-function and invisibly returns its
plotted values in each interval.

## Details

The function plots a horizontal segment for each interval of the time
domain, representing the baseline hazard. The boundaries of each segment
are marked with colored dots, and subsequent segments are intentionally
left unconnected to reflect the discrete nature of the intervals. By
default, the heights are the fitted hazards \\\exp(\hat\phi_k)\\. Set
`normalize = TRUE` to plot a shape with unit integral instead.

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

plot_bas_hazard(result)

# }
```
