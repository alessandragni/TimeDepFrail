# Boundary Flip of the Interval-Specific Frailty Parameters

For each \\\gamma_k\\ at a bound of its range (with the tolerance of
`near_bounds`), sets it to the opposite bound and maximizes the
log-likelihood with respect to \\\phi_k\\, through
[`optimize()`](https://rdrr.io/r/stats/optimize.html). The move is
accepted if it increases the log-likelihood by more than `tol_ll`; the
intervals are processed in order, each from the current point.

As \\\gamma_k \to 0\\, \\\epsilon\_{jk}\\ tends to the constant
\\\mu_2\\; as \\\gamma_k \to \infty\\, it converges in distribution to
zero, although its mean remains fixed and its variance diverges. Neither
limit removes common frailty. A shift of \\\phi_k\\ can partly
compensate for the change, motivating this joint move when
coordinate-wise searches settle in different boundary regimes.

## Usage

``` r
AdPaik_boundary_flip(
  params,
  loglik,
  params_range_min,
  params_range_max,
  dataset,
  centre,
  time_axis,
  dropout_matrix,
  e_matrix,
  tol_ll,
  tol_optimize
)
```

## Arguments

- params:

  Numerical vector of length \\n_p\\ with the starting point.

- loglik:

  Log-likelihood at `params`.

- params_range_min, params_range_max:

  Numerical vectors of length \\n_p\\ with the parameter bounds.

- dataset, centre, time_axis, dropout_matrix, e_matrix:

  Data and design quantities, as in `ll_AdPaik_eval`.

## Value

A list with the parameters (Params), their log-likelihood
(Loglikelihood), the number of accepted flips (NFlips) and the labels of
the flipped parameters (Flipped).
