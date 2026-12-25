# The nonlinear optimizer keeps the adaptive transform fixed within an outer
# iteration. Differentiate that same finite sum, including the density ratio.
check_integral <- function (adaptive, sparse, logistic, diagonal) {
    X <- cbind(1, c(-0.2, 0.4, -0.5, 0.8, 0.1))
    Z <- cbind(1, c(0.6, -0.3, 0.2, 0.9, -0.8))
    y <- c(0, 1, 2, 1, 0)
    weights <- c(1.25, 0.75)
    theta <- if (diagonal) c(0.2, -0.4, -0.3, -0.5) else c(0.2, -0.4, -0.3, 0.25, -0.5)
    modes <- matrix(data = 0, nrow = 2, ncol = 2)
    factors <- array(data = 0, dim = c(2, 2, 2))
    evaluate <- function (par, refresh) {
        L <- if (diagonal) diag(x = exp(x = par[3:4] / 2)) else
            matrix(data = c(exp(x = par[3]), par[4], 0, exp(x = par[5])), nrow = 2)
        canonical_integral(X = X, Z = Z, y = y, trials = c(2, 4, 3, 2, 1),
            eta = X %*% par[1:2] + 0.1, sizes = c(2L, 3L), weights = weights,
            L = L, diagonal = diagonal, logistic = logistic, adaptive = adaptive,
            sparse = sparse, order = 9L, modes = modes, factors = factors,
            refresh = refresh, em = FALSE, final = TRUE)
    }
    fit <- evaluate(par = theta, refresh = TRUE)
    modes <- fit$modes
    factors <- fit$factors
    expect_equal(object = colSums(x = fit$beta_scores),
                 expected = -fit$gradient[1:2], tolerance = 1e-11)
    expect_equal(object = colSums(x = fit$D_scores),
                 expected = -fit$gradient[-(1:2)], tolerance = 1e-11)
    # Check every column independently, including mixed second derivatives.
    for (j in seq_along(along.with = theta)) {
        step <- 1e-5
        change <- numeric(length = length(x = theta))
        change[j] <- step
        plus <- evaluate(par = theta + change, refresh = FALSE)
        minus <- evaluate(par = theta - change, refresh = FALSE)
        expected <- sum(weights * (plus$ll - minus$ll)) / (2 * step)
        expect_equal(object = fit$gradient[j], expected = expected, tolerance = 1e-7)
        expected <- drop(x = (minus$gradient - plus$gradient) / (2 * step))
        expect_equal(object = fit$information[, j], expected = expected, tolerance = 1e-7)
    }
}

for (adaptive in c(TRUE, FALSE)) for (sparse in c(TRUE, FALSE)) {
    test_that(desc = paste("likelihood derivatives, adaptive", adaptive, "sparse", sparse),
              code = {
        check_integral(adaptive = adaptive, sparse = sparse, logistic = TRUE, diagonal = TRUE)
        check_integral(adaptive = adaptive, sparse = sparse, logistic = FALSE, diagonal = FALSE)
    })
}

test_that(desc = "large groups retain finite likelihoods and analytic posterior moments", code = {
    # At zero the log likelihood is below the underflow threshold. The mode
    # is exactly zero and the posterior information is 1 + 2000 / 4.
    out <- canonical_integral(X = matrix(data = 1), Z = matrix(data = 1),
        y = 1000, trials = 2000, eta = 0, sizes = 1L, weights = 1,
        L = matrix(data = 1), diagonal = FALSE, logistic = TRUE, adaptive = TRUE,
        sparse = FALSE, order = 1L, modes = matrix(data = 0),
        factors = array(data = 0, dim = c(1, 1, 1)), refresh = TRUE, em = TRUE, final = FALSE)
    expect_equal(object = out$ll[1], expected = -2000 * log(x = 2) - log(x = 501) / 2)
    expect_equal(object = out$information[1, 1], expected = 500)
    expect_equal(object = out$factors[1]^2, expected = 1 / 501)
})

test_that(desc = "custom likelihoods and noncanonical links keep the R path", code = {
    custom <- poisson()
    custom$log_dens <- poisson_log_dens
    expect_false(object = canonical_family(family = custom))
    expect_false(object = canonical_family(family = binomial(link = "probit")))
    expect_true(object = canonical_family(family = binomial()))
    expect_true(object = canonical_family(family = poisson()))
})

test_that(desc = "binomial counts, offsets and group weights agree with a direct sum", code = {
    dat <- data.frame(id = rep(x = 1:8, each = 3), x = rep(x = -1:1, times = 8),
                      off = seq(from = -0.5, to = 0.5, length.out = 24),
                      y = c(1,2,4, 0,1,1, 0,0,1, 2,3,4, 1,2,2, 0,1,2, 2,3,3, 0,1,1))
    w <- seq(from = 0.5, to = 1.5, length.out = 8)
    fit <- mixed_model(fixed = cbind(y, 4 - y) ~ x + offset(off), random = ~1 | id,
                       family = binomial(), data = dat, weights = w, adaptive = FALSE,
                       nAGQ = 21)
    rule <- quadLik::hermite_rule(order = 21)
    beta <- fixef(object = fit)
    lp <- beta[1] + beta[2] * dat$x + dat$off
    logp <- function (i) {
        rows <- dat$id == i
        eta <- outer(X = lp[rows], Y = sqrt(x = fit$D[1, 1]) * rule$x, FUN = "+")
        prob <- dbinom(x = dat$y[rows], size = 4, prob = plogis(q = eta))
        log(x = sum(rule$w * apply(X = prob, MARGIN = 2L, FUN = prod)))
    }
    reference <- w * vapply(X = 1:8, FUN = logp, FUN.VALUE = 0)
    expect_equal(object = as.numeric(x = logLik(object = fit)),
                 expected = sum(reference), tolerance = 1e-10)
    expect_equal(object = unname(obj = fit$logLik_contributions),
                 expected = reference, tolerance = 1e-10)
})

test_that(desc = "a custom Poisson density and score override the canonical implementation", code = {
    dat <- data.frame(id = rep(x = 1:8, each = 3), x = rep(x = -1:1, times = 8),
                      y = c(1,2,4, 0,1,1, 0,0,1, 2,3,7, 1,2,2, 0,1,2, 2,3,9, 0,1,1))
    custom <- poisson()
    calls <- 0L
    custom$log_dens <- function (y, eta, mu_fun, phis, eta_zi)
        dpois(x = y, lambda = 2 * mu_fun(eta = eta), log = TRUE)
    custom$score_eta_fun <- function (y, mu_y, phis, eta_zi) {
        calls <<- calls + 1L
        y - 2 * mu_y
    }
    fit <- mixed_model(fixed = y ~ x, random = ~1 | id, data = dat, family = custom,
                       adaptive = FALSE, nAGQ = 21, tol3 = 1e-12)
    expect_gt(object = calls, expected = 0)
    # Doubling the rate is equivalent to an offset of log(2).
    ref <- update(object = fit, family = poisson())
    expect_equal(object = fixef(object = fit) + c(log(x = 2), 0),
                 expected = fixef(object = ref), tolerance = 1e-5)
    expect_equal(object = as.numeric(x = logLik(object = fit)),
                 expected = as.numeric(x = logLik(object = ref)), tolerance = 1e-8)
})

test_that(desc = "a binomial proportion needs trial counts", code = {
    dat <- data.frame(id = rep(x = 1:4, each = 2), y = rep(x = c(0.2, 0.8), times = 4))
    expect_error(object = suppressWarnings(expr = mixed_model(
        fixed = y ~ 1, random = ~1 | id, data = dat, family = binomial())),
        regexp = "binary outcomes")
})

test_that(desc = "adaptive sparse-grid sandwich scores scale with group weights", code = {
    dat <- data.frame(id = rep(x = 1:8, each = 3), x = rep(x = -1:1, times = 8),
                      y = c(1,2,4, 0,1,1, 0,0,1, 2,3,7, 1,2,2, 0,1,2, 2,3,9, 0,1,1))
    custom <- poisson()
    custom$log_dens <- poisson_log_dens
    custom$score_eta_fun <- function (y, mu_y, phis, eta_zi) y - mu_y
    fit <- mixed_model(fixed = y ~ x, random = ~1 | id, data = dat, family = custom,
                       iter_EM = 3, quadrature = "GK", tol3 = 1e-12)
    doubled <- update(object = fit, weights = rep(x = 2, times = 8))
    expect_equal(object = vcov(object = doubled, sandwich = TRUE),
                 expected = vcov(object = fit, sandwich = TRUE), tolerance = 1e-4)
})
