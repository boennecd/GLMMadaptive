# The R and native profilers both use SIGPROF. Run each in a fresh R process.
args <- commandArgs(trailingOnly = TRUE)
library(package = GLMMadaptive, lib.loc = args[1])
source(file = "workloads.R")
version <- args[2]
cpu <- identical(x = args[3], y = "cpu")
cases <- main_cases
if (cpu) {
    dyn.load(x = "sampling.so")
    cases <- setdiff(x = cases, y = "custom_GH11")
}
for (case in cases) {
    prefix <- paste(version, case, sep = "-")
    t <- system.time(expr = warm <- fit_case(case = case))[["elapsed"]]
    n <- max(2L, ceiling(x = 4 / t))
    if (cpu) {
        started <- .C("sample_start", paste0(prefix, ".cpu"), ok = 0L)
        stopifnot(started$ok == 1L)
        for (i in seq_len(length.out = 2L * n)) fit <- fit_case(case = case)
        invisible(.C("sample_stop"))
    } else {
        Rprofmem(filename = paste0(prefix, ".alloc"), threshold = 0)
        fit <- fit_case(case = case)
        Rprofmem(NULL)
        Rprof(filename = paste0(prefix, ".rprof"), interval = 0.01)
        for (i in seq_len(length.out = n)) fit <- fit_case(case = case)
        Rprof(NULL)
    }
    cat(prefix, n, "\n")
}
