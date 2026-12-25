# Rscript benchmark/compare.R /path/to/master-library /path/to/pr-library
# Install each revision in its own library first. The two workers take turns.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 2L)
paths <- normalizePath(path = args, mustWork = TRUE)

prepare <- function (path) {
    library(package = GLMMadaptive, lib.loc = path)
    set.seed(seed = 127)
    id <- rep(x = 1:60, each = 8)
    x <- rep(x = seq(from = -1, to = 1, length.out = 8), times = 60)
    eta <- 0.3 + 0.6*x + rnorm(n = 60)[id] + 0.7*x*rnorm(n = 60)[id]
    dat <- data.frame(id = factor(x = id), x = x,
                      y = rpois(n = 480, lambda = exp(x = eta)),
                      z = rbinom(n = 480, size = 1, prob = plogis(q = eta)))
    assign(x = "dat", value = dat, envir = globalenv())
    as.character(x = packageVersion(pkg = "GLMMadaptive", lib.loc = path))
}

measure <- function (case) {
    dat <- get(x = "dat", envir = globalenv())
    fit_model <- function () {
        if (case == "logistic")
            return(mixed_model(fixed = z ~ x, random = ~1 | id, data = dat, family = binomial()))
        if (case == "poisson_slope")
            return(mixed_model(fixed = y ~ x, random = ~x | id, data = dat, family = poisson()))
        if (case %in% c("one", "high"))
            return(mixed_model(fixed = y ~ x, random = ~1 | id, data = dat, family = poisson(),
                               nAGQ = if (case == "one") 1 else 32))
        if (case == "logistic_slope")
            return(mixed_model(fixed = z ~ x, random = ~x | id, data = dat,
                               family = binomial(), nAGQ = 15))
        mixed_model(fixed = z ~ x, random = ~x | id, data = dat, family = binomial(),
                    adaptive = startsWith(x = case, prefix = "A"),
                    quadrature = if (grepl(pattern = "GK", x = case)) "GK" else "GH",
                    nAGQ = 15, GK_level = if (endsWith(x = case, suffix = "10")) 10 else 16)
    }
    elapsed <- system.time(expr = fit <- fit_model())[["elapsed"]]
    data.frame(case = case, elapsed = elapsed, converged = isTRUE(x = fit$converged),
               logLik = as.numeric(x = logLik(object = fit)),
               beta = paste(fixef(object = fit), collapse = ";"),
               D = paste(fit$D, collapse = ";"))
}

compare <- function (paths) {
    cl <- parallel::makeCluster(spec = 2L)
    on.exit(expr = parallel::stopCluster(cl = cl))
    parallel::clusterApply(cl = cl, x = paths, fun = prepare)
    common <- c("logistic", "poisson_slope", "one", "high", "logistic_slope")
    extra <- c("FGH", "AGK16", "FGK16", "AGK10", "FGK10")
    results <- list()
    set.seed(seed = 52)
    for (cases in list(common, extra)) for (round in 0:7) {
        for (case in sample(x = cases)) {
            workers <- if (case %in% extra) 2L else if (round %% 2L) 2:1 else 1:2
            for (j in workers) {
                res <- parallel::clusterCall(cl = cl[j], fun = measure, case = case)[[1]]
                if (round > 0) results[[length(x = results) + 1L]] <-
                    data.frame(round = round, revision = c("master", "PR")[j], res)
            }
        }
    }
    do.call(what = rbind, args = results)
}
results <- compare(paths = paths)
stopifnot(all(results$converged))
print(x = aggregate(x = elapsed ~ revision + case, data = results, FUN = median))
write.csv(x = results, file = "quadLik-timings.csv", row.names = FALSE)
