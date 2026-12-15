# Coordinate Ascent of the 'Adapted Paik et al.'s Model' Log-Likelihood

Maximizes the log-likelihood from a given starting point by repeated
one-dimensional maximizations with respect to one parameter at a time
(runs), as described in `AdPaikModel`. The first \\n_p\\ runs use cyclic
orders of the parameters and the following ones random permutations,
drawn from the current random number stream.

## Usage

``` r
AdPaik_coordinate_ascent(
  params,
  params_range_min,
  params_range_max,
  n_run,
  dataset,
  centre,
  time_axis,
  dropout_matrix,
  e_matrix,
  tol_ll,
  tol_optimize,
  verbose = FALSE,
  print_previous_ll_values = c(FALSE, 3)
)
```

## Arguments

- params:

  Numerical vector of length \\n_p\\ with the starting point.

- params_range_min, params_range_max:

  Numerical vectors of length \\n_p\\ with the parameter bounds.

- n_run:

  Maximum number of runs.

- dataset, centre, time_axis, dropout_matrix, e_matrix:

  Data and design quantities, as in `ll_AdPaik_eval`.

- tol_ll, tol_optimize, verbose, print_previous_ll_values:

  As in `AdPaikModel`.

## Value

A list with the parameters maximizing the log-likelihood over the runs
(Params), their log-likelihood (Loglikelihood), whether the
log-likelihood tolerance was met (Status) and the number of runs
performed (NRun).
