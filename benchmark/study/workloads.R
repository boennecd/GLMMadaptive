make_data <- function (groups, seed) {
    set.seed(seed = seed)
    n <- 10L * groups
    id <- rep(x = seq_len(length.out = groups), each = 10L)
    x <- rep(x = seq(from = -1, to = 1, length.out = 10), times = groups)
    w <- runif(n = n, min = -1, max = 1)
    eta <- 0.3 + x * 0.4 - w * 0.2 + 0.7 * rnorm(n = groups)[id] +
        x * 0.5 * rnorm(n = groups)[id] + w * 0.5 * rnorm(n = groups)[id]
    y <- rpois(n = n, lambda = exp(x = eta))
    z <- rbinom(n = n, size = 1L, prob = plogis(q = eta))
    excess <- y * rbinom(n = n, size = 1L, prob = 0.7)
    data.frame(id = factor(x = id), x = x, w = w, y = y, z = z, excess = excess)
}
datasets <- list(intercept = make_data(groups = 500, seed = 1279),
                 slope = make_data(groups = 180, seed = 1280),
                 three = make_data(groups = 60, seed = 1281),
                 custom = make_data(groups = 60, seed = 1282))
fit_case <- function (case) {
    kind <- sub(pattern = "_.*", replacement = "", x = case)
    dat <- datasets[[kind]]
    order <- as.integer(x = sub(pattern = ".*[HK]", replacement = "", x = case))
    control <- if (grepl(pattern = "GK", x = case))
        list(quadrature = "GK", GK_level = order) else list(nAGQ = order)
    switch(kind,
        intercept = mixed_model(fixed = z ~ x + w, random = ~1 | id, data = dat,
                                family = binomial(), control = control),
        slope = mixed_model(fixed = y ~ x + w, random = ~x | id, data = dat,
                            family = poisson(), control = control),
        three = mixed_model(fixed = y ~ x + w, random = ~x + w || id, data = dat,
                            family = poisson(), control = control),
        custom = mixed_model(fixed = excess ~ x + w, random = ~1 | id, data = dat,
                             family = zi.poisson(), zi_fixed = ~1, control = control))
}
main_cases <- c("intercept_GH11", "slope_GH11", "three_GH7", "custom_GH11")
extra_cases <- c("slope_GK10", "slope_GK16", "three_GH5", "three_GH9",
                 "three_GK7", "three_GK9", "three_GK10")
