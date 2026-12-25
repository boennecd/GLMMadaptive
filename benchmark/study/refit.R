# Use the .rds files from study.R. Compare fitted estimates with the estimates
# from two higher-order adaptive GH fits at the same convergence settings.
args <- commandArgs(trailingOnly = TRUE)
library(package = GLMMadaptive, lib.loc = args[1])
source(file = "workloads.R")

parameters <- function (model) {
    stopifnot(isTRUE(x = model$converged))
    list(beta = fixef(object = model), D = model$D, se = sqrt(x = diag(x = vcov(object = model))))
}

compare <- function (kind, orders) {
    cases <- grep(pattern = paste0("^", kind, "_"), x = c(main_cases, extra_cases), value = TRUE)
    high <- paste0(kind, "_GH", orders)
    target <- parameters(model = fit_case(case = high[2]))
    difference <- function (case) {
        fit <- if (case == high[1]) fit_case(case = case) else
            readRDS(file = paste0("native-", case, ".rds"))
        estimates <- parameters(model = fit)
        largest <- function (name) max(abs(x = estimates[[name]] - target[[name]]))
        data.frame(case = case, reference = high[2], beta = largest(name = "beta"),
                   D = largest(name = "D"), se = largest(name = "se"))
    }
    do.call(what = rbind, args = lapply(X = c(high[1], cases), FUN = difference))
}
print(x = compare(kind = "slope", orders = c(19L, 23L)))
print(x = compare(kind = "three", orders = c(13L, 15L)))
