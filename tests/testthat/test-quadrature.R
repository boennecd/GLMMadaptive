test_that(desc = "the one-point rule uses the mode and the Laplace factor", code = {
    grid <- GH_grid(order = 1, q = 2, adaptive = TRUE)
    expect_equal(object = grid$nodes, expected = matrix(data = 0, nrow = 2))
    expect_equal(object = grid$weights, expected = 2 * pi)
})

test_that(desc = "the tensor grid integrates standard normal moments", code = {
    grid <- GH_grid(order = 3, q = 2, adaptive = TRUE)
    x <- grid$nodes[1, ]
    y <- grid$nodes[2, ]
    prob <- grid$weights * dnorm(x = x) * dnorm(x = y)
    expect_equal(object = sum(prob), expected = 1, tolerance = 1e-13)
    expect_equal(object = sum(prob * x * y), expected = 0, tolerance = 1e-13)
    expect_equal(object = sum(prob * x^4 * y^2), expected = 3, tolerance = 1e-13)
})

test_that(desc = "fractional quadrature orders are rejected", code = {
    expect_error(object = GH_grid(order = 2.5, q = 1, adaptive = TRUE), regexp = "nAGQ")
})

test_that(desc = "adaptive quadrature reproduces a Poisson random-slope fit", code = {
    set.seed(seed = 127)
    id <- rep(x = 1:60, each = 8)
    x <- rep(x = seq(from = -1, to = 1, length.out = 8), times = 60)
    eta <- 0.3 + 0.6 * x + rnorm(n = 60)[id] + 0.7 * x * rnorm(n = 60)[id]
    dat <- data.frame(id = factor(x = id), x = x,
                      y = rpois(n = 480, lambda = exp(x = eta)))
    fit <- mixed_model(fixed = y ~ x, random = ~ x | id, data = dat,
                       family = poisson(), tol3 = 1e-12)
    expect_error(object = update(object = fit, quadrature = "GK", adaptive = FALSE,
                                 GK_level = 10), regexp = "Non-positive Genz-Keister")
    # GLMMadaptive 0.9-9 (90d40ba), before replacing gauher().
    # Use the same tight stopping tolerance for both fits. With the default
    # tolerance the EM finite differences in 0.9-9 change the stopping point.
    expect_true(object = isTRUE(x = fit$converged))
    expect_equal(object = as.numeric(x = logLik(object = fit)),
                 expected = -840.05424074, tolerance = 1e-8)
    expect_equal(object = as.numeric(x = fixef(object = fit)),
                 expected = c(0.32072034, 0.67072636), tolerance = 1e-5)
    expect_equal(object = fit$D[1, 2], expected = 0.05939728, tolerance = 1e-5)
})

test_that(desc = "sparse grids retain signed weights and integrate mixed moments", code = {
    grid <- gk_grid(q = 3, level = 9)
    expect_true(object = any(grid$weights < 0))
    expect_equal(object = sum(grid$weights), expected = 1, tolerance = 1e-12)
    x <- grid$nodes
    moment <- sum(grid$weights * x[1, ]^4 * x[2, ]^2 * x[3, ]^2)
    expect_equal(object = moment, expected = 3, tolerance = 1e-12)
    values <- matrix(data = c(-1000, -1000), nrow = 1)
    expect_equal(object = log_integral(values = values, w = c(2, -1), trial = FALSE),
                 expected = -1000)
    expect_error(object = log_integral(values = values, w = c(1, -2), trial = FALSE),
                 regexp = "Non-positive")
})

test_that(desc = "all four quadrature choices fit a logistic random intercept", code = {
    set.seed(seed = 127)
    id <- rep(x = 1:60, each = 8)
    x <- rep(x = seq(from = -1, to = 1, length.out = 8), times = 60)
    eta <- 0.3 + 0.6 * x + rnorm(n = 60)[id] + 0.7 * x * rnorm(n = 60)[id]
    dat <- data.frame(id = factor(x = id), x = x,
                      z = rbinom(n = 480, size = 1, prob = plogis(q = eta)))
    for (adaptive in c(TRUE, FALSE)) for (rule in c("GH", "GK")) {
        fit <- mixed_model(fixed = z ~ x, random = ~ 1 | id, data = dat,
                           family = binomial(), adaptive = adaptive, quadrature = rule,
                           nAGQ = 21, GK_level = 16)
        expect_true(object = isTRUE(x = fit$converged))
        expect_true(object = all(is.finite(x = vcov(object = fit))))
        expect_true(object = any(abs(x = ranef(object = fit)) > 0.1))
        expect_equal(object = length(x = fit$post_vars), expected = 60L)
        if (!adaptive && rule == "GH") {
            # A common factor cancels between the two sandwich components.
            doubled <- update(object = fit, weights = rep(x = 2, times = 60))
            expect_equal(object = vcov(object = doubled, sandwich = TRUE),
                         expected = vcov(object = fit, sandwich = TRUE), tolerance = 1e-4)
        }
        # Compare with direct integration of the binomial likelihood at the
        # fitted parameters. The fixed rules need more points for tail groups.
        beta <- fixef(object = fit)
        likelihood <- function (i) {
            rows <- id == i
            conditional <- function (b) {
                lp <- beta[1] + beta[2] * x[rows]
                p <- plogis(q = outer(X = lp, Y = b, FUN = "+"))
                ll <- dbinom(x = dat$z[rows], size = 1, prob = p, log = TRUE)
                exp(x = colSums(x = ll)) * dnorm(x = b, sd = sqrt(x = fit$D[1, 1]))
            }
            log(x = integrate(f = conditional, lower = -Inf, upper = Inf,
                              rel.tol = 1e-9)$value)
        }
        reference <- sum(vapply(X = 1:60, FUN = likelihood, FUN.VALUE = 0))
        expect_lt(object = abs(x = as.numeric(x = logLik(object = fit)) - reference),
                  expected = if (adaptive) 1e-5 else 0.01)
    }
})

test_that(desc = "quadrature controls reject unsupported rules and levels", code = {
    control <- list(adaptive = FALSE, quadrature = "GK", GK_level = 1)
    expect_error(object = quadrature_grid(control = control, q = 2), regexp = "one-point")
    control$GK_level <- 17
    expect_error(object = quadrature_grid(control = control, q = 2), regexp = "GK_level")
    control$quadrature <- "unknown"
    expect_error(object = quadrature_grid(control = control, q = 2), regexp = "quadrature")
    control$adaptive <- NA
    expect_error(object = quadrature_grid(control = control, q = 2), regexp = "adaptive")
})
