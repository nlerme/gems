// SPDX-License-Identifier: MIT
#pragma once
#include "flow.hpp"
#include <functional>
#include <initializer_list>
#include <numeric>

namespace gems {
// Factor indices use the order in pairs and triples. The first label varies fastest.
template <class C> struct Energy {
    using Unary = std::function<C(int, int)>;
    using Pair = std::function<C(int, int, int)>;
    using Triple = std::function<C(int, int, int, int)>;
    int n, L;
    Unary unary;
    Pair pairwise, majorant;
    Triple ternary;
    std::vector<std::array<int, 2>> pairs;
    std::vector<std::array<int, 3>> triples;
    Energy(int sites, int labels) : n(sites), L(labels) {
        require(n > 0 && n < INT32_MAX && L > 0 && L <= INT32_MAX / 2, "Invalid model dimensions");
    }
    void validate() const {
        index_of_size(pairs.size());
        index_of_size(triples.size());
        require(pairs.empty() || pairwise, "Missing pairwise costs");
        require(triples.empty() || ternary, "Missing ternary costs");
        auto test = [&](auto v) {
            for (std::size_t i = 0; i < v.size(); i++) {
                require(v[i] >= 0 && v[i] < n, "Site outside the model");
                for (std::size_t j = 0; j < i; j++)
                    require(v[i] != v[j], "A factor needs distinct sites");
            }
        };
        for (auto& a : pairs)
            test(a);
        for (auto& a : triples)
            test(a);
    }
    void labels(const Labels& u) const {
        require(u.size() == std::size_t(n), "Wrong labeling size");
        for (int x : u)
            require(x >= 0 && x < L, "Label outside alphabet");
    }
    Labels wta() const {
        Labels u(n);
        if (unary)
            for (int p = 0; p < n; p++) {
                Real best = checked(unary(p, 0));
                for (int a = 1; a < L; a++) {
                    Real v = checked(unary(p, a));
                    if (v < best) {
                        best = v;
                        u[p] = a;
                    }
                }
            }
        return u;
    }
    Real evaluate(const Labels& u) const {
        labels(u);
        Real total = 0;
        auto add = [&](C c) {
            total = checked(total + checked(c));
            if constexpr (std::is_integral_v<C>) {
                if (std::abs(total) >=
                    std::ldexp(Real(1), std::min(63, std::numeric_limits<Real>::digits)))
                    throw std::overflow_error("Integer energy accumulation overflow");
            }
        };
        if (unary)
            for (int p = 0; p < n; p++)
                add(unary(p, u[p]));
        int i = 0;
        for (auto f : pairs)
            add(pairwise(i++, u.at(f[0]), u.at(f[1])));
        i = 0;
        for (auto f : triples)
            add(ternary(i++, u.at(f[0]), u.at(f[1]), u.at(f[2])));
        return total;
    }
    void set_unary(std::vector<C> data) {
        require(data.size() == std::size_t(n) * L || data.size() == std::size_t(L),
                "Expected L by N unary data");
        const int stride = data.size() == std::size_t(L) ? 0 : L;
        unary = [d = std::move(data), stride](int p, int a) {
            return d.at(a + std::size_t(p) * stride);
        };
    }
    void set_pairs(std::vector<std::array<int, 2>> sites, std::vector<C> data) {
        const std::size_t page = std::size_t(L) * L;
        require(data.size() == page ||
                    (data.size() % page == 0 && data.size() / page == sites.size()),
                "Wrong pairwise table");
        std::size_t stride = data.size() == page ? 0 : page;
        pairs = std::move(sites);
        pairwise = [d = std::move(data), stride, l = L](int i, int a, int b) {
            return d.at(i * stride + a + std::size_t(l) * b);
        };
    }
    void set_triples(std::vector<std::array<int, 3>> sites, std::vector<C> data) {
        require(Real(L) * L * L <= Real(data.size()) || sites.empty(), "Wrong ternary table");
        if (sites.empty()) {
            triples.clear();
            ternary = {};
            return;
        }
        std::size_t page = std::size_t(L) * L * L;
        require(data.size() == page ||
                    (data.size() % page == 0 && data.size() / page == sites.size()),
                "Wrong ternary table");
        std::size_t stride = data.size() == page ? 0 : page;
        triples = std::move(sites);
        ternary = [d = std::move(data), stride, l = std::size_t(L)](int i, int a, int b, int c) {
            return d.at(i * stride + a + l * (b + l * c));
        };
    }
};

struct Domains {
    Labels data, offset{0};
    explicit Domains(int n = 0) {
        offset.reserve(std::size_t(n) + 1);
        data.reserve(2 * std::size_t(n));
    }
    void finish() { offset.push_back(index_of_size(data.size())); }
    void add(std::initializer_list<int> values) {
        data.insert(data.end(), values);
        finish();
    }
    int size(int p) const { return offset[p + 1] - offset[p]; }
    int operator()(int p, int i) const { return data[offset[p] + i]; }
};

enum class Bound { Exact, Expansion, Extended };
struct Candidate {
    Labels labels;
    bool bounded = false;
};

namespace detail {
// Mixed finite differences give a multilinear polynomial in ordered thresholds.
template <class C> class Reduction {
    const Energy<C>& e;
    const Labels& current;
    const Domains& d;
    Bound mode;
    Network<C> g;
    std::vector<Real> linear;
    Labels first, old;
    bool bounded = false;
    int bit(int p, int i) const { return first[p] + i - 1; }
    void pair(int x, int y, Real coefficient) {
        if (!coefficient)
            return;
        if (coefficient > 0)
            throw std::domain_error("Non-submodular factor in this move");
        Real w = -coefficient;
        Real a = std::is_integral_v<C> ? std::floor(w / 2) : w / 2;
        Real b = w - a;
        g.edge(x, y, a, b);
        linear[x] -= b;
        linear[y] -= a;
    }
    void unary_terms(int p) {
        if (!e.unary || d.size(p) == 1)
            return;
        Real prev = checked(e.unary(p, d(p, 0)));
        for (int i = 1; i < d.size(p); ++i) {
            Real now = checked(e.unary(p, d(p, i)));
            linear[bit(p, i)] += now - prev;
            prev = now;
        }
    }
    void pair_terms(int f, int p, int q) {
        int n = d.size(p), m = d.size(q);
        if (n == 1 && m == 1)
            return;
        bool use = mode == Bound::Extended && n > 1 && m > 1 && bool(e.majorant);
        auto val = [&](int i, int j) {
            int a = d(p, i), b = d(q, j);
            Real v = checked(e.pairwise(f, a, b));
            if (!use)
                return v;
            Real h = checked(e.majorant(f, a, b));
            require(h >= v && ((i != old[p] || j != old[q]) || h == v),
                    "Majorant must dominate and touch at the current pair");
            if (h != v)
                bounded = true;
            return h;
        };
        // A positive mixed difference c*x*y is bounded by c*x or c*y.
        // Choose a bound tight at the current threshold configuration.
        auto mixed = [&](int i, int j, Real c) {
            int x = bit(p, i), y = bit(q, j);
            if (c > 0 && mode != Bound::Exact && !use) {
                linear[old[p] < i || old[q] >= j ? x : y] += c;
                bounded = true;
            } else
                pair(x, y, c);
        };
        if (n <= 2 && m <= 2) {
            Real a = val(0, 0), b = m == 2 ? val(0, 1) : a, c = n == 2 ? val(1, 0) : a;
            if (n == 2)
                linear[bit(p, 1)] += c - a;
            if (m == 2)
                linear[bit(q, 1)] += b - a;
            if (n == 2 && m == 2)
                mixed(1, 1, (val(1, 1) - b) - (c - a));
            return;
        }
        std::vector<Real> row(m);
        for (int j = 0; j < m; j++) {
            row[j] = val(0, j);
            if (j)
                linear[bit(q, j)] += row[j] - row[j - 1];
        }
        for (int i = 1; i < n; i++) {
            Real last = 0;
            for (int j = 0; j < m; j++) {
                Real v = val(i, j), delta = v - row[j];
                row[j] = v;
                if (j)
                    mixed(i, j, delta - last);
                else
                    linear[bit(p, i)] += delta;
                last = delta;
            }
        }
    }
    void triple_terms(int f, int p, int q, int r) {
        const int n = d.size(p), m = d.size(q), l = d.size(r);
        if (n == 1 && m == 1 && l == 1)
            return;
        const Real count = Real(n) * m * l;
        if (count > INT32_MAX)
            throw std::length_error("Ternary restriction too large");
        std::array<Real, 8> small{};
        std::vector<Real> wide;
        if (count > 8)
            wide.resize(std::size_t(count));
        Real* data = count <= 8 ? small.data() : wide.data();
        auto a = [&](int i, int j, int k) -> Real& { return data[(k * m + j) * n + i]; };
        for (int k = 0; k < l; k++)
            for (int j = 0; j < m; j++)
                for (int i = 0; i < n; i++)
                    a(i, j, k) = checked(e.ternary(f, d(p, i), d(q, j), d(r, k)));
        for (int k = l - 1; k >= 0; k--)
            for (int j = m - 1; j >= 0; j--)
                for (int i = n - 1; i >= 0; i--) {
                    if (i)
                        a(i, j, k) -= a(i - 1, j, k);
                }
        for (int k = 0; k < l; k++)
            for (int j = m - 1; j > 0; j--)
                for (int i = 0; i < n; i++)
                    a(i, j, k) -= a(i, j - 1, k);
        for (int k = l - 1; k > 0; k--)
            for (int j = 0; j < m; j++)
                for (int i = 0; i < n; i++)
                    a(i, j, k) -= a(i, j, k - 1);
        for (int i = 1; i < n; i++)
            linear[bit(p, i)] += a(i, 0, 0);
        for (int j = 1; j < m; j++)
            linear[bit(q, j)] += a(0, j, 0);
        for (int k = 1; k < l; k++)
            linear[bit(r, k)] += a(0, 0, k);
        for (int i = 1; i < n; i++)
            for (int j = 1; j < m; j++)
                for (int k = 1; k < l; k++) {
                    Real t = a(i, j, k);
                    if (!t)
                        continue;
                    // -xyz = min_h h(2-x-y-z); +xyz uses the three pair products too.
                    if (t > 0) {
                        a(i, j, 0) += t;
                        a(i, 0, k) += t;
                        a(0, j, k) += t;
                    }
                    int h = g.node();
                    linear.push_back((t > 0 ? 1 : 2) * std::abs(t));
                    for (int x : {bit(p, i), bit(q, j), bit(r, k)})
                        pair(x, h, -std::abs(t));
                }
        for (int i = 1; i < n; i++)
            for (int j = 1; j < m; j++)
                pair(bit(p, i), bit(q, j), a(i, j, 0));
        for (int i = 1; i < n; i++)
            for (int k = 1; k < l; k++)
                pair(bit(p, i), bit(r, k), a(i, 0, k));
        for (int j = 1; j < m; j++)
            for (int k = 1; k < l; k++)
                pair(bit(q, j), bit(r, k), a(0, j, k));
    }

  public:
    Reduction(const Energy<C>& model, const Labels& u, const Domains& choices, Bound bound)
        : e(model), current(u), d(choices), mode(bound), first(e.n), old(e.n, -1) {}
    Candidate solve(const FlowOptions& options) {
        require(d.offset.size() == std::size_t(e.n) + 1 && d.offset.front() == 0 &&
                    d.offset.back() == index_of_size(d.data.size()),
                "Wrong number of domains");
        bool grid = options.engine == Engine::GridCut;
        if (grid) {
            auto [x, y, z] = options.shape;
            require(x > 0 && y > 0 && z > 0 && Real(x) * y * z == e.n,
                    "Grid dimensions must match sites");
        }
        bool binary = true;
        for (int p = 0; p < e.n; p++) {
            require(d.offset[p + 1] > d.offset[p] && d.offset[p + 1] <= int(d.data.size()),
                    "Empty or invalid domain");
            binary &= d.size(p) <= 2;
            for (int i = 0; i < d.size(p); i++) {
                int a = d(p, i);
                require(a >= 0 && a < e.L, "Proposal outside alphabet");
                if (current[p] == a)
                    old[p] = i;
            }
            require(old[p] >= 0, "Move must retain the current label");
        }
        int count = 0;
        for (int p = 0; p < e.n; p++) {
            first[p] = count;
            count += grid && binary ? 1 : d.size(p) - 1;
        }
        if (grid)
            count = std::max(count, e.n);
        g.balance.resize(count);
        linear.resize(count);
        g.edges.reserve(e.pairs.size());
        for (int p = 0; p < e.n; p++)
            unary_terms(p);
        int f = 0;
        for (auto a : e.pairs)
            pair_terms(f++, a[0], a[1]);
        f = 0;
        for (auto a : e.triples)
            triple_terms(f++, a[0], a[1], a[2]);
        Real pos = 0, neg = 0;
        for (int i = 0; i < g.size(); i++) {
            g.balance[i] = number<C>(linear[i]);
            if (linear[i] > 0)
                pos += g.balance[i];
            else
                neg -= g.balance[i];
        }
        if (!binary) {
            // Either constant bit pattern is feasible, hence this finite upper bound.
            Real bound = std::min(pos, neg);
            Real hard = std::is_integral_v<C> ? bound + 1 : 2 * bound + 1;
            require(hard > bound, "Chain bound overflow");
            for (int p = 0; p < e.n; p++)
                for (int j = 2; j < d.size(p); j++)
                    g.edge(bit(p, j - 1), bit(p, j), hard);
        }
        linear.clear();
        linear.shrink_to_fit();
        auto cut = maxflow(g, options);
        Labels u(e.n);
        for (int p = 0; p < e.n; p++) {
            int t = 0;
            for (int i = 1; i < d.size(p); i++)
                if (cut.sink[bit(p, i)]) {
                    if (i != t + 1)
                        throw std::logic_error("Invalid threshold chain");
                    t = i;
                }
            u[p] = d(p, t);
        }
        return {std::move(u), bounded};
    }
};
} // namespace detail
template <class C>
Candidate restrict_move(const Energy<C>& e, const Labels& u, const Domains& d,
                        FlowOptions options = {}, Bound bound = Bound::Exact) {
    e.validate();
    e.labels(u);
    return detail::Reduction<C>(e, u, d, bound).solve(options);
}
} // namespace gems
