#include <RcppArmadillo.h>
#include <quadLik/gaussian/genz-keister.h>
#include <map>

namespace {
using workspace = quadLik::simple_mem_stack<double>;

// quadLik exposes its grid through integrate(). Record the nodes on the first
// pass. Sign changes and permutations preserve Smolyak weights, so the second
// pass only needs one indicator per distinct sorted absolute coordinate tuple.
class grid_reader : public quadLik::integrand {
    mutable std::map<std::vector<double>, size_t> groups;
    mutable std::vector<size_t> group;
    mutable std::vector<size_t> first;
    mutable size_t offset = 0;
    bool reading_weights = false;
    mutable Rcpp::NumericMatrix nodes;

public:
    grid_reader(int q, size_t count) : group(count), nodes(q, count) {}
    size_t n_vars() const override { return nodes.nrow(); }
    size_t n_out() const override { return reading_weights ? first.size() : 1; }

    void eval(double const *x, size_t n, double *out, workspace &) const override {
        std::fill_n(out, n * n_out(), 0.);
        if (reading_weights) {
            for (size_t i = 0; i < n; ++i) {
                size_t const k = group[offset + i];
                if (first[k] == offset + i)
                    out[i + n * k] = 1.;
            }
        } else {
            std::vector<double> key(n_vars());
            for (size_t i = 0; i < n; ++i) {
                for (size_t j = 0; j < n_vars(); ++j) {
                    double const value = x[i + n * j];
                    nodes(j, offset + i) = value;
                    key[j] = std::abs(value);
                }
                std::sort(key.begin(), key.end());
                auto const entry = groups.emplace(key, groups.size());
                if (entry.second) first.push_back(offset + i);
                group[offset + i] = entry.first->second;
            }
        }
        offset += n;
    }

    Rcpp::List read(quadLik::gaussian::genz_keister_grid const &grid) {
        workspace mem;
        quadLik::integrate(grid, *this, mem);
        reading_weights = true;
        offset = 0;
        auto const weights = quadLik::integrate(grid, *this, mem);
        Rcpp::NumericVector w(group.size());
        for (size_t i = 0; i < group.size(); ++i)
            w[i] = weights[group[i]];
        return Rcpp::List::create(Rcpp::_["nodes"] = nodes, Rcpp::_["weights"] = w);
    }
};
}

// [[Rcpp::export]]
Rcpp::List gk_grid(int q, int level) {
    auto const grid = quadLik::gaussian::make_genz_keister_grid(q, level);
    if (grid.n_points() > INT_MAX) Rcpp::stop("Too many quadrature points");
    return grid_reader(q, grid.n_points()).read(grid);
}
