# Plot Posterior Frailty Variances

Plots the posterior variance of the full frailty or a selected component
for each cluster.

## Usage

``` r
plot_post_frailty_var(
  result,
  flag_eps = FALSE,
  flag_alpha = FALSE,
  xlim = NULL,
  ylim = NULL,
  xlab = "Time",
  ylab = "Values",
  main = "Posterior frailty variances",
  cex = 0.7,
  pch_type = rep_len(1:25, length(result$ClusterCodes)),
  color_bg = rep("black", length(result$ClusterCodes)),
  cex_legend = 0.7,
  pos_legend = "topright"
)
```

## Arguments

- result:

  A fitted `AdPaik` object returned by
  [`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md).

- flag_eps:

  Logical. Select the interval-specific component \\\epsilon\_{jk}\\.

- flag_alpha:

  Logical. Select the common component \\\alpha_j\\.

- xlim:

  Horizontal limits. By default, the fitted time domain plus space for
  the legend; with `flag_alpha = TRUE`, defaults to `c(0.95, 1.05)`.

- ylim:

  Vertical limits. Defaults to the range of the plotted values.

- xlab, ylab:

  Axis labels.

- main:

  Plot title.

- cex:

  Point size relative to the default.

- pch_type:

  Plotting symbols, one per cluster in `result$ClusterCodes` order.
  Defaults to symbols 1 through 25, repeated as needed.

- color_bg:

  Colors, one per cluster in `result$ClusterCodes` order. Used as point
  fill colors for symbols supporting a fill and as legend colors.
  Defaults to black for every cluster.

- cex_legend:

  Size multiplier for the legend. Defaults to 0.7.

- pos_legend:

  A legend position such as `"topright"`, or two numeric coordinates.

## Value

Draws a plot as a side effect. Use
[`post_frailty_var()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_var.md)
to obtain the plotted values.

## Details

Plots the same unnormalized quantities returned by
[`post_frailty_var()`](https://alessandragni.github.io/TimeDepFrail/reference/post_frailty_var.md).
The full posterior variance includes twice the covariance between the
components; it is not just the sum of their variances. Interval-specific
values are shown at interval midpoints and joined by lines. With
`flag_alpha = TRUE`, the common component is shown at x = 1 for each
cluster. Only one component flag may be `TRUE`. See
[`AdPaikModel()`](https://alessandragni.github.io/TimeDepFrail/reference/AdPaikModel.md)
for the model and posterior interpretation.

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
#> Warning: Parameter standard errors and Wald intervals unavailable: observed information is numerically singular, after fixing parameters at or near an optimization boundary (parameter indices: 6, 9, 10). Returning NA; inspect convergence, parameter bounds, and identifiability.

# Define variables for plotting the variances
pch_type <- c(21, 22, 23, 24, 25, 21)
color_bg <- c("darkblue", rep("red", 5))

plot_post_frailty_var(result, pch_type = pch_type, color_bg = color_bg)

 # }                     
```
