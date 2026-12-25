# Run from the directory containing workloads.R. Supply the master, R-only
# integration and native package library directories, in that order.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 3L)
paths <- normalizePath(path = args, mustWork = TRUE)
source(file = "workloads.R")

prepare <- function (path) {
    library(package = GLMMadaptive, lib.loc = path)
    source(file = "workloads.R")
    stopifnot(normalizePath(path = find.package(package = "GLMMadaptive")) ==
              file.path(path, "GLMMadaptive"))
    path
}
measure <- function (case, version, round) {
    elapsed <- system.time(expr = fit <- fit_case(case = case))
    if (round == 0L)
        saveRDS(object = fit, file = paste0(version, "-", case, ".rds"))
    se <- sqrt(x = diag(x = vcov(object = fit)))
    data.frame(round = round, case = case, version = version,
        seconds = elapsed[["elapsed"]], cpu = sum(elapsed[1:2]),
        converged = isTRUE(x = fit$converged), ll = as.numeric(x = logLik(object = fit)),
        beta = paste(c(fixef(object = fit), fit$gammas), collapse = ";"),
        D = paste(fit$D, collapse = ";"), se = paste(se, collapse = ";"))
}
study <- function (paths, rounds, cases, output) {
    workers <- parallel::makeCluster(spec = 3L)
    on.exit(expr = parallel::stopCluster(cl = workers))
    parallel::clusterApply(cl = workers, x = paths, fun = prepare)
    versions <- c("master", "Rgrid", "native")
    # Use all six permutations equally often across the measured rounds.
    orders <- list(1:3, 3:1, c(2, 1, 3), c(3, 1, 2), c(1, 3, 2), c(2, 3, 1))
    set.seed(seed = 2041)
    first <- TRUE
    for (round in 0:rounds) {
        for (case in sample(x = cases)) {
            idx <- if (case %in% main_cases) orders[[round %% 6 + 1L]] else 3L
            for (j in idx) {
                res <- parallel::clusterCall(cl = workers[j], fun = measure,
                    case = case, version = versions[j], round = round)[[1]]
                write.table(x = res, file = output, sep = ",", row.names = FALSE,
                            col.names = first, append = !first)
                first <- FALSE
                stopifnot(res$converged, is.finite(x = res$ll))
            }
        }
        message("Completed round ", round)
    }
}
if (identical(x = Sys.getenv(x = "CUSTOM_ONLY"), y = "yes")) {
    study(paths = paths, rounds = 30L, cases = "custom_GH11", output = "custom.csv")
} else {
    study(paths = paths, rounds = 6L, cases = c(main_cases, extra_cases), output = "study.csv")
}
