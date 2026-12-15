library(TimeDepFrail)
close <- function(x, y) stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-10,
                                                check.attributes = FALSE)))

# Compare a three-level factor (non-alphabetical reference, unused level), an
# ordered factor, and a second character covariate against explicit dummy data.
dat <- data.frame(t = rep(c(.2, .6, 1.1, 1.4, 1.8, 2.1), 4),
                  category = factor(rep(c("C", "A", "B"), 8),
                                    levels = c("C", "A", "unused", "B")),
                  x = rep(c(-1, 0, 1, .5), 6),
                  band = rep(c("no", "yes"), 12),
                  g = rep(letters[1:4], each = 6))
manual <- transform(dat, categoryA = as.numeric(category == "A"),
                    categoryB = as.numeric(category == "B"),
                    bandyes = as.numeric(band == "yes"))
lower <- c(-4, -1, .1, .1, .1)
upper <- c(0, 1, .9, 1, 1)
fit_model <- function(formula, data) {
  set.seed(41)
  suppressWarnings(AdPaikModel(formula, data, 0:2, lower, upper,
    n_extrarun = 0, tol_optimize = .01))
}
f <- t ~ category + x + band + cluster(g)
explicit <- fit_model(t ~ categoryA + categoryB + x + bandyes + cluster(g), manual)
fit <- fit_model(f, dat)
stopifnot(identical(names(coef(fit)), c("categoryA", "categoryB", "x", "bandyes")))
close(fit$OptimalParameters, explicit$OptimalParameters)
close(fit$Loglikelihood, explicit$Loglikelihood)
close(survivalAdPaik(fit)[, -1], survivalAdPaik(explicit)[, -1])

# Prediction must not depend on R's global contrast settings.
previous <- options(contrasts = c("contr.sum", "contr.poly"))
close(survivalAdPaik(fit)[, -1], survivalAdPaik(explicit)[, -1])
dat$category <- ordered(dat$category, levels = levels(dat$category))
ordered_fit <- fit_model(f, dat)
close(ordered_fit$OptimalParameters, explicit$OptimalParameters)
close(survivalAdPaik(ordered_fit)[, -1], survivalAdPaik(explicit)[, -1])
options(previous)

# The one-dimensional diagnostic must use the same factor contrasts as fitting.
slice_factor <- AdPaik_1D(f, dat, 0:2, 3, TRUE, fit$OptimalParameters,
                         lower, upper, n_iter = 1, flag_plot = FALSE)
slice_manual <- AdPaik_1D(t ~ categoryA + categoryB + x + bandyes + cluster(g),
                         manual, 0:2, 3, TRUE, explicit$OptimalParameters,
                         lower, upper, n_iter = 1, flag_plot = FALSE)
close(slice_factor, slice_manual)

# Character coding retains the alphabetical reference used by existing fits.
dat$category <- as.character(dat$category)
manual$categoryB <- as.numeric(dat$category == "B")
manual$categoryC <- as.numeric(dat$category == "C")
character_fit <- fit_model(f, dat)
alphabetical <- fit_model(t ~ categoryB + categoryC + x + bandyes + cluster(g), manual)
close(character_fit$OptimalParameters, alphabetical$OptimalParameters)
close(survivalAdPaik(character_fit)[, -1], survivalAdPaik(alphabetical)[, -1])
cat("Categorical covariate checks passed.\n")
