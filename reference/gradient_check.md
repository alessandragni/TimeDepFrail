# First-Order Optimality Check at the Estimated Parameters

Evaluates the finite-difference gradient of the log-likelihood at the
reported optimum, to check numerically whether it satisfies the
first-order optimality conditions of the box-constrained maximization.

## Usage

``` r
gradient_check(
  loglik_q,
  optimal_params,
  params_range_min,
  params_range_max,
  inference,
  labels,
  h = 1e-05
)
```

## Arguments

- loglik_q:

  Function returning the log-likelihood at a transformed parameter
  vector.

- optimal_params:

  Numerical vector of optimal parameters, of length \\n_p\\.

- params_range_min, params_range_max:

  Numerical vectors of length \\n_p\\ with the parameter bounds.

- inference:

  Inference metadata returned as the 'inference' attribute of
  `params_se`.

- labels:

  Character vector of length \\n_p\\ naming the parameters.

- h:

  Relative finite-difference step on the transformed scale.

## Value

A list of class 'GradientCheck' with the gradient on the original and
transformed scales, the projected gradient, its maximum absolute
component and Euclidean norm, the parameters at their lower and upper
bounds, the relative distance to the optimum (NA when the information is
unavailable) and the step used.

## Details

The gradient is computed by centered differences on the logit(mu1),
log(nu), log(gamma) scales, where every step stays inside the parameter
space, and converted to the original parameter scale by the chain rule.
The step for transformed coordinate \\q_i\\ is \\h \max(1, \|q_i\|)\\.

A parameter within 1e-5 \* max(1, abs(parameter)) of a bound (the same
tolerance used for parameter inference) only needs a gradient that does
not point back inside its range: non-positive at a lower bound and
non-negative at an upper bound. The projected gradient equals the
gradient for interior parameters and keeps only the component pointing
inside the range for parameters at a bound, so it is zero at a
constrained stationary point.

When the observed information of the parameters not at a bound is
available (see `params_se`), the relative distance to the optimum
\\g^\top H^{-1} g / n\\, over those \\n\\ parameters, is also returned,
as reported by `frailtypack`; it does not depend on the parameter scale.
