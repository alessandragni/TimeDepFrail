# One Start of the 'Adapted Paik et al.'s Model' Maximization

Runs the coordinate-wise search from a starting point and then
alternates boundary flips (`AdPaik_boundary_flip`) and coordinate-wise
searches, for at most L flip rounds. Each resumed search has a fresh run
budget. Rounds stop when no flip increases the log-likelihood by more
than `tol_ll`.

## Usage

``` r
AdPaik_fit_start(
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

The list returned by `AdPaik_coordinate_ascent` for the final search,
with NRun counting the runs of all the searches and Flips the number of
accepted flips.
