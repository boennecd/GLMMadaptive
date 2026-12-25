# Use the native likelihood only for the two standard canonical families.
# In particular, a user-supplied log density must always take precedence.
canonical_family <- function (family) {
    if (!is.null(x = family$log_dens) || !is.null(x = family$score_eta_fun))
        return(FALSE)
    standard <- switch(family$family, binomial = binomial(), poisson = poisson())
    !is.null(x = standard) && identical(x = family$link, y = standard$link) &&
        identical(x = family$linkinv, y = standard$linkinv, ignore.environment = TRUE)
}

canonical_fit <- function (y, X, Z, id, offset, family, initial, control, penalty, weights) {
    p <- ncol(x = X)
    q <- ncol(x = Z)
    sizes <- tabulate(bin = id)
    n <- length(x = sizes)
    logistic <- family$family == "binomial"
    sparse <- control$quadrature == "GK"
    adaptive <- control$adaptive
    order <- if (sparse) control$GK_level else control$nAGQ
    if (is.null(x = offset)) offset <- 0
    if (is.null(x = weights)) weights <- rep(x = 1, times = n)
    if (logistic && (any(y < 0 | y != floor(x = y)) ||
                     (NCOL(x = y) == 1L && any(y > 1))))
        stop("Use binary outcomes or two columns of integer binomial counts.")
    trials <- if (NCOL(x = y) == 2L) rowSums(x = y) else rep(x = 1, times = length(x = y))
    if (is.matrix(x = y)) y <- y[, 1L]
    normalizer <- if (logistic) lchoose(n = trials, k = y) else -lgamma(x = y + 1)
    constants <- drop(x = rowsum(x = normalizer, group = id, reorder = FALSE))
    diagonal <- !is.matrix(x = initial$D)
    D <- if (diagonal) diag(x = initial$D, nrow = q) else initial$D
    beta <- unname(obj = initial$betas)
    index <- seq_len(length.out = p)
    modes <- matrix(data = 0, nrow = n, ncol = q)
    factors <- array(data = 0, dim = c(q, q, n))

    encode <- function (beta, D) {
        c(beta, if (diagonal) log(x = diag(x = D)) else chol_transf(x = D))
    }
    # The upper triangle is packed by column, as in chol_transf().
    unpack <- function (theta) {
        if (diagonal) return(diag(x = exp(x = theta[-index] / 2), nrow = q))
        U <- matrix(data = 0, nrow = q, ncol = q)
        U[upper.tri(x = U, diag = TRUE)] <- theta[-index]
        diag(U) <- exp(x = diag(x = U))
        t(x = U)
    }
    evaluate <- function (theta, refresh, em, final, trial) {
        beta <- theta[index]
        L <- unpack(theta = theta)
        if (trial && (any(!is.finite(x = L)) || any(diag(x = L) == 0)))
            return(list(value = Inf))
        ans <- canonical_integral(X = X, Z = Z, y = y, trials = trials,
            eta = drop(x = X %*% beta) + offset, sizes = sizes, weights = weights,
            L = L, diagonal = diagonal, logistic = logistic, adaptive = adaptive,
            sparse = sparse, order = order, modes = modes, factors = factors,
            refresh = refresh, em = em, final = final)
        if (!is.null(x = ans$invalid)) {
            if (trial) return(list(value = Inf))
            if (sparse)
                stop("Non-positive Genz-Keister integral for group ", ans$invalid,
                     ". Change 'GK_level' or use 'GH'.")
            stop("Invalid Gauss-Hermite integral for group ", ans$invalid, ".")
        }
        if (refresh) {
            modes <<- ans$modes
            factors <<- ans$factors
        }
        ans$contributions <- weights * (drop(x = ans$ll) + constants)
        ans$value <- -sum(ans$contributions)
        ans$score <- -as.numeric(x = ans$gradient)
        if (em || final)
            ans$information <- (ans$information + t(x = ans$information)) / 2
        if (penalty$penalized) {
            delta <- beta - penalty$pen_mu
            precision <- rep_len(x = penalty$pen_sigma, length.out = p)^(-2)
            v <- delta * precision
            denom <- penalty$pen_df + sum(delta * v)
            scale <- (penalty$pen_df + p) / denom
            ans$value <- ans$value + 0.5 * (penalty$pen_df + p) *
                log(x = denom / penalty$pen_df)
            ans$score[index] <- ans$score[index] + scale * v
            if (em || final)
                ans$information[index, index] <- ans$information[index, index] +
                    scale * (diag(x = precision, nrow = p) - 2 * tcrossprod(x = v) / denom)
        }
        ans
    }

    converged <- FALSE
    theta <- encode(beta = beta, D = D)
    previous <- -Inf
    for (it in seq_len(length.out = control$iter_EM)) {
        refresh <- adaptive && (it == 1L || it %% control$update_GH_every == 0L)
        step <- evaluate(theta = theta, refresh = refresh, em = TRUE, final = FALSE, trial = FALSE)
        ll <- -step$value
        current <- c(beta, if (diagonal) diag(x = D) else D[lower.tri(x = D, diag = TRUE)])
        if (control$verbose) cat("\nEM iteration", it, " log likelihood", ll, "\n")
        if (adaptive && it > 4 && ll > previous &&
            (max(abs(x = current - last) / (abs(x = current) + control$tol1)) < control$tol2 ||
             ll - previous < control$tol3 * (abs(x = ll) + control$tol3))) {
            converged <- TRUE
            attr(converged, "during_EM") <- TRUE
            break
        }
        previous <- ll
        last <- current
        beta <- beta - drop(x = solve(a = nearPD(M = step$information), b = step$score))
        D <- step$second / sum(weights)
        if (diagonal) D <- diag(x = diag(x = D), nrow = q)
        if (sparse && inherits(x = try(expr = chol(x = D), silent = TRUE), what = "try-error"))
            stop("Indefinite Genz-Keister second moment. Change 'GK_level' or use 'GH'.")
        theta <- encode(beta = beta, D = D)
        if (any(abs(x = beta[-1L]) > control$max_coef_value))
            stop("Large coefficient during EM. Rescale covariates or set 'iter_EM = 0'.")
    }

    # The optimizer often asks for the value and gradient at the same point.
    # Cache both for this outer iteration only, while the transform is fixed.
    cached <- function (thetas) {
        if (!identical(x = thetas, y = at)) {
            result <<- evaluate(theta = thetas, refresh = FALSE, em = FALSE,
                                final = FALSE, trial = TRUE)
            at <<- thetas
        }
        result
    }
    objective <- function (thetas, ...) cached(thetas = thetas)$value
    gradient <- function (thetas, ...) cached(thetas = thetas)$score
    scales <- c(rep(x = control$parscale_betas, times = p),
                rep(x = control$parscale_D, times = length(x = theta) - p))
    cl <- NULL
    if (!converged && control$optimizer == "optimParallel" && control$iter_qN_outer > 0) {
        cl <- parallel::makeCluster(spec = 2L)
        on.exit(expr = parallel::stopCluster(cl = cl), add = TRUE)
    }
    if (!converged) for (it in seq_len(length.out = control$iter_qN_outer)) {
        at <- theta
        result <- evaluate(theta = theta, refresh = adaptive, em = FALSE, final = FALSE, trial = FALSE)
        opt <- optFun(start = theta, objective = objective, gradient = gradient,
                      parscale = scales, control = control, cluster = cl)
        theta <- opt$par
        if (any(abs(x = theta[index][-1L]) > control$max_coef_value))
            stop("Large coefficient during optimization. Rescale covariates.")
        if (opt$convergence == 0) {
            converged <- TRUE
            break
        }
        control$iter_qN <- control$iter_qN + control$iter_qN_incr
    }

    fit <- evaluate(theta = theta, refresh = TRUE, em = FALSE, final = TRUE, trial = FALSE)
    vars <- lapply(X = seq_len(length.out = n), FUN = function (i)
        tcrossprod(x = matrix(data = factors[, , i], nrow = q)))
    list(coefficients = theta[index], D = tcrossprod(x = unpack(theta = theta)),
         phis = NULL, gammas = NULL, post_modes = modes, post_vars = vars,
         logLik = -fit$value, logLik_contributions = fit$contributions,
         Hessian = fit$information, converged = converged,
         score_vect_contributions = list(score.betas = fit$beta_scores,
             score.D = fit$D_scores, score.phis = NULL, score.gammas = NULL))
}
