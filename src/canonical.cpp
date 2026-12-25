#include <RcppArmadillo.h>
#include <quadLik/gaussian/hermite.h>
#include <quadLik/gaussian/genz-keister-cache.h>
#include <quadLik/likelihood.h>

namespace {
using workspace = quadLik::simple_mem_stack<double>;
using arma::mat;
using arma::vec;
using arma::uword;

// Work with the linear predictor directly, including in the tails. Constants
// independent of the random effects are added once per group in R.
struct observation {
    double logp, residual, information;
    observation(bool logistic, double y, double trials, double eta) {
        if (logistic) {
            double const e = std::exp(-std::abs(eta)), d = 1 + e;
            logp = (eta > 0 ? y - trials : y) * eta - trials * std::log1p(e);
            residual = eta > 0 ? y - trials + trials * e / d : y - trials * e / d;
            information = trials * e / (d * d);
        } else {
            information = std::exp(eta);
            logp = y * eta - information;
            residual = y - information;
        }
    }
};

struct model {
    mat const &X, &Z;
    vec const &y, &trials, &eta;
    bool logistic;
    mat const &inverse, &precision;
};

// The posterior is strictly log concave
// for both canonical links with a positive definite Gaussian prior.
struct posterior {
    model const &m;
    uword begin, end;

    double evaluate(vec const &b, vec &score, mat &info, bool derivatives) const {
        vec const prior = m.precision * b;
        double value = -0.5 * arma::dot(b, prior);
        if (derivatives) {
            score = -prior;
            info = m.precision;
        }
        for (uword i = begin; i < end; ++i) {
            auto const z = m.Z.row(i);
            observation obs(m.logistic, m.y[i], m.trials[i], m.eta[i] + arma::dot(z, b));
            value += obs.logp;
            if (derivatives) {
                score += obs.residual * z.t();
                info += obs.information * z.t() * z;
            }
        }
        return value;
    }

    // Return the same inverse upper Cholesky orientation as GLMMadaptive.
    mat adapt(vec &b) const {
        vec score;
        mat info;
        for (int iter = 0; iter < 100; ++iter) {
            double const value = evaluate(b, score, info, true);
            if (!std::isfinite(value))
                Rcpp::stop("Non-finite log posterior at the initial mode");
            mat U = arma::chol(info);
            vec step = arma::solve(arma::trimatu(U),
                                   arma::solve(arma::trimatl(U.t()), score));
            double gain = arma::dot(step, score);
            if (gain <= 1e-16)
                return arma::inv(arma::trimatu(U));
            double scale = 1;
            while (gain > 1e-10 &&
                   !(evaluate(b + scale * step, score, info, false) >=
                     value + 1e-4 * scale * gain)) {
                scale *= 0.5;
                if (scale < 1e-15)
                    Rcpp::stop("Posterior mode line search failed");
            }
            b += scale * step;
        }
        Rcpp::stop("Posterior mode did not converge");
    }
};

// One entry per free lower Cholesky element, in GLMMadaptive's row order.
// Diagonal fits parameterize log variances, full fits log standard deviations.
struct component {
    uword row, col;
    double derivative, rate;
};

struct cluster : quadLik::integrand {
    model const &m;
    std::vector<component> const &components;
    bool adaptive, em, final;
    uword p, q, d;
    uword begin = 0, end = 0;
    vec center;
    mat factor;
    double correction = 0, shift = 0;
    mutable double largest;
    mutable vec b, v, u, score, residual, design;
    mutable mat hessian;

    cluster(model const &model_data, std::vector<component> const &pars,
            bool adapt, bool expectation, bool inference)
        : m(model_data), components(pars), adaptive(adapt), em(expectation),
          final(inference), p(m.X.n_cols), q(m.Z.n_cols),
          d(em ? p : p + pars.size()), center(q), factor(q, q),
          b(q), v(q), u(q), score(d), design(d),
          hessian(em || final ? d : 0, em || final ? d : 0) {}

    size_t n_vars() const override { return q; }
    size_t n_out() const override {
        return 1 + d + hessian.n_elem + (em ? q*q : 0) + (final ? end - begin : 0);
    }

    // For a frozen adaptive transform only the normal density depends on L.
    // v = L^{-1} b and u = D^{-1} b. The derivative w.r.t. L_ij is u_i v_j
    // minus the derivative of log |L|. Include the log-diagonal chain rule.
    void prior_derivatives() const {
        u = m.inverse.t() * v;
        for (uword a = 0; a < components.size(); ++a) {
            auto const &s = components[a];
            uword i = s.row, j = s.col;
            score[p+a] = s.derivative * u[i] * v[j] - s.rate;
            if (!final) continue;
            for (uword c = 0; c < components.size(); ++c) {
                auto const &t = components[c];
                uword k = t.row, l = t.col;
                double du = -m.precision(i,k) * v[l] - m.inverse(l,i) * u[k];
                double dv = -m.inverse(j,k) * v[l];
                hessian(p+a,p+c) = s.derivative * t.derivative * (du * v[j] + u[i] * dv);
                if (a == c)
                    hessian(p+a,p+c) += s.rate * s.derivative * u[i] * v[j];
            }
        }
    }

    void eval(double const *points, size_t count, double *out, workspace &) const override {
        std::fill_n(out, n_out() * count, 0.);
        for (size_t r = 0; r < count; ++r) {
            for (uword k = 0; k < q; ++k) v[k] = points[r + count*k];
            b = center + factor * v;
            double logp = correction;
            if (adaptive) {
                logp += 0.5 * arma::dot(v, v);
                v = m.inverse * b;
                logp -= 0.5 * arma::dot(v, v);
            }
            score.zeros();
            hessian.zeros();
            for (uword i = begin; i < end; ++i) {
                double const eta = m.eta[i] + arma::dot(m.Z.row(i), b);
                observation obs(m.logistic, m.y[i], m.trials[i], eta);
                logp += obs.logp;
                if (final) residual[i-begin] = obs.residual;
                for (uword j = 0; j < p; ++j) design[j] = m.X(i,j);
                // Fixed nodes move with L, so differentiate the predictor.
                if (!adaptive && !em) {
                    for (uword j = 0; j < components.size(); ++j) {
                        auto const &s = components[j];
                        design[p+j] = m.Z(i,s.row) * v[s.col] * s.derivative;
                        if (final)
                            hessian(p+j,p+j) += obs.residual * design[p+j] * s.rate;
                    }
                }
                uword const active = adaptive ? p : d;
                for (uword j = 0; j < active; ++j) {
                    score[j] += obs.residual * design[j];
                    if (em || final) {
                        double const tmp = -obs.information * design[j];
                        for (uword k = 0; k < active; ++k)
                            hessian(k,j) += tmp * design[k];
                    }
                }
            }
            if (std::isnan(logp) || logp == arma::datum::inf)
                throw std::domain_error("Non-finite conditional likelihood");
            largest = std::max(largest, logp);
            if (logp - shift > 500 || logp - shift < -745) continue;
            if (adaptive && !em) prior_derivatives();
            double const f = std::exp(logp - shift);
            size_t pos = r;
            auto emit = [&](double value) { out[pos] = f * value; pos += count; };
            emit(1.);
            for (double s : score) emit(s);
            if (final) hessian += score * score.t();
            for (double h : hessian) emit(h);
            if (em)
                for (double x : b) for (double y : b) emit(x*y);
            if (final)
                for (double value : residual) emit(value);
        }
    }

    template<class Rule>
    void integrate(Rule const &rule, std::vector<double> &result, workspace &mem) {
        result.resize(n_out());
        largest = -arma::datum::inf;
        shift = 0;
        quadLik::integrate(result.data(), rule, *this, mem);
        // Only extreme clusters need another traversal. Use the maximum of
        // the transformed log integrand, including the density correction.
        if (std::isfinite(largest) && (largest > 500 || largest < -500)) {
            shift = largest;
            quadLik::integrate(result.data(), rule, *this, mem);
        }
    }
};
} // namespace

// [[Rcpp::export]]
Rcpp::List canonical_integral(arma::mat const &X, arma::mat const &Z,
    arma::vec const &y, arma::vec const &trials, arma::vec const &eta,
    Rcpp::IntegerVector sizes, arma::vec const &weights, arma::mat const &L,
    bool diagonal, bool logistic, bool adaptive, bool sparse, int order,
    arma::mat modes, arma::cube factors, bool refresh, bool em, bool final) {
    uword const n = sizes.size(), p = X.n_cols, q = Z.n_cols;
    if (!n || !p || !q || Z.n_rows != X.n_rows || y.n_elem != X.n_rows ||
        trials.n_elem != X.n_rows || eta.n_elem != X.n_rows || weights.n_elem != n ||
        L.n_rows != q || L.n_cols != q || modes.n_rows != n || modes.n_cols != q ||
        factors.n_slices != n || factors.n_rows != q || factors.n_cols != q ||
        (em && final) || order < 1)
        Rcpp::stop("Inconsistent canonical model inputs");

    mat const inverse = arma::inv(arma::trimatl(L));
    mat const precision = inverse.t() * inverse;
    model data{X, Z, y, trials, eta, logistic, inverse, precision};
    std::vector<component> pars;
    for (uword i = 0; i < q; ++i) {
        for (uword j = diagonal ? i : 0; j <= i; ++j) {
            double const rate = i == j ? (diagonal ? 0.5 : 1.) : 0.;
            pars.push_back({i, j, rate ? rate * L(i,j) : 1., rate});
        }
    }
    cluster problem(data, pars, adaptive, em, final);
    uword const d = problem.d;
    vec loglik(n), gradient(d, arma::fill::zeros);
    mat curvature(em || final ? d : 0, em || final ? d : 0, arma::fill::zeros);
    mat second(em ? q : 0, em ? q : 0, arma::fill::zeros);
    mat beta_scores(final ? X.n_rows : 0, p);
    mat D_scores(final ? n : 0, pars.size());
    workspace mem;
    std::vector<double> result;
    double const logdet = arma::sum(arma::log(L.diag()));
    for (uword g = 0; g < n; ++g) {
        if (g % 64 == 0) Rcpp::checkUserInterrupt();
        problem.begin = problem.end;
        if (sizes[g] <= 0 || static_cast<uword>(sizes[g]) > X.n_rows - problem.begin)
            Rcpp::stop("Invalid group sizes");
        problem.end += sizes[g];
        if (refresh) {
            vec b = modes.row(g).t();
            factors.slice(g) = posterior{data, problem.begin, problem.end}.adapt(b);
            modes.row(g) = b.t();
        }
        if (adaptive) {
            problem.center = modes.row(g).t();
            problem.factor = factors.slice(g);
            problem.correction = arma::sum(arma::log(problem.factor.diag())) - logdet;
        } else {
            problem.center.zeros();
            problem.factor = L;
        }
        if (final) problem.residual.set_size(sizes[g]);
        try {
            if (sparse)
                problem.integrate(quadLik::gaussian::genz_keister_cached{size_t(order)}, result, mem);
            else
                problem.integrate(quadLik::gaussian::hermite{order}, result, mem);
            double const mass = result[0];
            quadLik::log_likelihood(result.data(), 1 + d + (final ? d*d : 0), d);
            loglik[g] = result[0] + problem.shift;
            double const w = weights[g];
            for (uword j = 0; j < d; ++j) gradient[j] += w * result[1+j];
            auto const extra = result.data() + 1 + d;
            for (uword j = 0; j < curvature.n_elem; ++j)
                curvature[j] -= w * (em ? extra[j] / mass : extra[j]);
            if (em)
                for (uword j = 0; j < q*q; ++j) second[j] += w * extra[p*p+j] / mass;
            if (final) {
                for (uword i = problem.begin; i < problem.end; ++i)
                    beta_scores.row(i) = (-w * extra[d*d+i-problem.begin] / mass) * X.row(i);
                for (uword j = 0; j < pars.size(); ++j)
                    D_scores(g,j) = -w * result[1+p+j];
            }
        } catch (std::domain_error const &) {
            return Rcpp::List::create(Rcpp::_["invalid"] = g + 1);
        }
    }
    if (problem.end != X.n_rows) Rcpp::stop("Incomplete group sizes");
    return Rcpp::List::create(Rcpp::_["ll"] = loglik, Rcpp::_["gradient"] = gradient,
        Rcpp::_["information"] = curvature, Rcpp::_["second"] = second,
        Rcpp::_["modes"] = modes, Rcpp::_["factors"] = factors,
        Rcpp::_["beta_scores"] = beta_scores, Rcpp::_["D_scores"] = D_scores);
}
