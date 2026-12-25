# The order checks below use direct sums in R, independent of the native
# likelihood, its derivatives, and quadLik's C++ integration routines.
source(file = "workloads.R")
reference <- function (case, fit, order) {
    kind <- sub(pattern = "_.*", replacement = "", x = case)
    data <- datasets[[kind]]
    q <- ncol(x = fit$D)
    rule <- quadLik::hermite_rule(order = order)
    idx <- as.matrix(x = expand.grid(rep(x = list(seq_len(length.out = order)), times = q)))
    nodes <- matrix(data = rule$x[idx], ncol = q)
    log_weights <- rowSums(x = matrix(data = log(x = rule$w[idx]), ncol = q))
    log_weights <- log_weights + rowSums(x = nodes^2) / 2
    inv <- solve(a = chol(x = fit$D))
    log_weights <- log_weights + sum(log(x = diag(x = inv)))
    design <- cbind(1, data$x, data$w)
    eta <- drop(x = design %*% fit$coefficients)
    by_group <- split(x = seq_len(length.out = nrow(x = data)), f = data$id)
    contribution <- function (i) {
        rows <- by_group[[i]]
        U <- chol(x = fit$post_vars[[i]])
        b <- sweep(x = nodes %*% U, MARGIN = 2L, STATS = fit$post_modes[i, ], FUN = "+")
        lp <- eta[rows] + design[rows, seq_len(length.out = q), drop = FALSE] %*% t(x = b)
        if (kind == "intercept") {
            terms <- dbinom(x = data$z[rows], size = 1, prob = plogis(q = lp), log = TRUE)
        } else if (kind == "custom") {
            p <- plogis(q = fit$gammas[1])
            prob <- dpois(x = data$excess[rows], lambda = exp(x = lp))
            terms <- log(x = (1-p)*prob + p*(data$excess[rows] == 0))
        } else {
            terms <- dpois(x = data$y[rows], lambda = exp(x = lp), log = TRUE)
        }
        total <- colSums(x = terms) + log_weights + sum(log(x = diag(x = U))) -
            rowSums(x = (b %*% inv)^2) / 2
        peak <- max(total)
        peak + log(x = sum(exp(x = total - peak)))
    }
    sum(vapply(X = seq_along(along.with = by_group), FUN = contribution, FUN.VALUE = 0))
}
for (case in c(main_cases, extra_cases)) {
    fit <- readRDS(file = paste0("native-",case,".rds"))
    orders <- if (ncol(x = fit$D) == 3) c(17L, 25L) else c(31L, 51L)
    ref <- vapply(X = orders, FUN = reference, case = case, fit = fit, FUN.VALUE = 0)
    error <- fit$logLik - ref[2]
    print(x = data.frame(case, ref = ref[2], difference = diff(x = ref), error = error), digits = 12)
}
