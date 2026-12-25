validate_quadrature <- function (control) {
    if (!is.logical(x = control$adaptive) || length(x = control$adaptive) != 1L ||
        is.na(x = control$adaptive))
        stop("'adaptive' must be TRUE or FALSE.")
    if (identical(x = control$quadrature, y = "GH")) {
        validate_order(order = control$nAGQ)
        order <- control$nAGQ
    } else if (identical(x = control$quadrature, y = "GK")) {
        level <- control$GK_level
        if (!is.numeric(x = level) || length(x = level) != 1L || !level %in% 1:16)
            stop("'GK_level' must be an integer from 1 through 16.")
        order <- level
    } else {
        stop("'quadrature' must be 'GH' or 'GK'.")
    }
    if (!control$adaptive && order == 1L)
        stop("A fixed one-point rule cannot estimate random-effects variances.")
    invisible(x = NULL)
}

quadrature_grid <- function (control, q) {
    validate_quadrature(control = control)
    if (control$quadrature == "GH") {
        grid <- GH_grid(order = control$nAGQ, q = q, adaptive = control$adaptive)
    } else {
        grid <- gk_grid(q = q, level = control$GK_level)
        if (control$adaptive) {
            log_density <- colSums(x = dnorm(x = grid$nodes, log = TRUE))
            grid$weights <- sign(x = grid$weights) *
                exp(x = log(x = abs(x = grid$weights)) - log_density)
        }
    }
    grid$adaptive <- control$adaptive
    grid
}

# Use a common scale for the positive and negative parts of a sparse rule.
# The optimizer can backtrack from an invalid trial, but posterior moments
# require a strictly positive denominator.
log_integral <- function (values, w, trial) {
    terms <- values + rep(x = log(x = abs(x = w)), each = nrow(x = values))
    if (all(w >= 0))
        return(rowLogSumExps(lx = terms))
    shift <- matrixStats::rowMaxs(x = terms)
    total <- drop(x = exp(x = terms - shift) %*% sign(x = w))
    bad <- !is.finite(x = total) | total <= 0
    if (any(bad)) {
        if (!trial)
            stop("Non-positive Genz-Keister integral. Change 'GK_level' or use 'GH'.")
        total[bad] <- 0
        shift[bad] <- 0
    }
    shift + log(x = total)
}

# Fixed quadrature integrates over the prior, so the Cholesky factor changes
# with every covariance proposal, including within a quasi-Newton iteration.
fixed_predictors <- function (nodes, D, Z, Z_zi) {
    b <- t(x = chol(x = D)) %*% nodes
    main <- seq_len(length.out = ncol(x = Z))
    list(Ztb = Z %*% b[main, , drop = FALSE],
         Z_zitb = if (!is.null(x = Z_zi)) Z_zi %*% b[-main, , drop = FALSE])
}
