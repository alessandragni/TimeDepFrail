## Submission summary

This is an update of TimeDepFrail from version 0.1.0 to 0.2.0.

The update corrects the marginal likelihood and the posterior frailty
computations of the adapted Paik et al. model. As a consequence, estimates,
log-likelihoods, standard errors, intervals and survival predictions can differ
from those of version 0.1.0. This is documented in NEWS.md, which advises users
to refit analyses performed with the previous version.

Other changes include standard errors from the full observed information
matrix, first-order optimality diagnostics, an optional multi-start fit and
stricter input checks. The full list is in NEWS.md.

## Change of maintainer address

The maintainer's email address has changed from alessandra.ragni@polimi.it to
alessandra.ragni@unibocconi.it, following a change of affiliation. The
maintainer is unchanged; the change can be confirmed from the previous address.

## Test environments

* local macOS 26.6 (aarch64), R 4.6.1
* win-builder, Windows Server 2022 x64, R-devel (2026-12-14 r91093 ucrt)

## R CMD check results

0 errors | 0 warnings | 0 notes on win-builder (R-devel).

* The local check gives one NOTE, stating that README.md and NEWS.md could not
  be checked because pandoc is not installed on the local machine.

## Reverse dependencies

There are currently no reverse dependencies on CRAN.

## Notes for the CRAN team

* The examples fit the model on a subset of the included dataset with a
  reduced search budget. Each takes a few seconds, but they are wrapped in
  `\donttest{}` because they may exceed 5 seconds on slower machines; with
  `--run-donttest` they take about one minute of CPU time in total.
* The multi-start tests use at most two cores, through `parallel::mclapply()`,
  and run sequentially on Windows.
