# Use the output of benchmark/compare.R. Recreate its data and evaluate
# the likelihood under the prior at the fitted parameters.
set.seed(seed = 127)
id <- rep(x = 1:60, each = 8)
x <- rep(x = seq(from = -1, to = 1, length.out = 8), times = 60)
eta <- 0.3 + 0.6*x + rnorm(n = 60)[id] + 0.7*x*rnorm(n = 60)[id]
d <- data.frame(id = factor(x = id), x = x, y = rpois(n = 480, lambda = exp(x = eta)),
                z = rbinom(n = 480, size = 1, prob = plogis(q = eta)))
fits <- read.csv(file = "quadLik-timings.csv", stringsAsFactors = FALSE)
fits <- fits[fits$round == 1 & (fits$case == "logistic_slope" | grepl(pattern = "G", x = fits$case)), ]
parse_values <- function(s) as.numeric(x = strsplit(x = s, split = ";")[[1]])
reference <- function(order, beta, cov) {
    rule <- quadLik::hermite_rule(order = order)
    nodes <- as.matrix(x = expand.grid(rule$x, rule$x)) %*% chol(x = cov)
    weights <- as.vector(x = outer(X = rule$w, Y = rule$w))
    design <- cbind(1, x[1:8])
    linear <- design %*% t(x = sweep(x = nodes, MARGIN = 2L, STATS = beta, FUN = "+"))
    response <- matrix(data = d$z, ncol = 8, byrow = TRUE)
    log_cond <- response %*% linear - rep(x = colSums(x = log1p(x = exp(x = linear))), each = 60)
    sum(log(x = exp(x = log_cond) %*% weights))
}
for (i in seq_len(length.out = nrow(x = fits))) {
    ll <- vapply(X = c(64L, 96L), FUN = reference, FUN.VALUE = 0,
                 beta = parse_values(s = fits$beta[i]),
                 cov = matrix(data = parse_values(s = fits$D[i]), nrow = 2))
    cat(fits$case[i], fits$revision[i], sprintf("%.12f", ll[2]),
        abs(x = diff(x = ll)), abs(x = fits$logLik[i] - ll[2]), "\n")
}
