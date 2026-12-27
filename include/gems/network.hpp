// SPDX-License-Identifier: MIT
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace gems {
using Real = long double;
using Labels = std::vector<int>;
inline void require(bool ok, const char* msg) {
    if (!ok)
        throw std::invalid_argument(msg);
}
inline int index_of_size(std::size_t n) {
    if (n >= std::size_t(std::numeric_limits<int>::max()))
        throw std::length_error("32-bit graph index limit");
    return static_cast<int>(n);
}
inline Real checked(Real v) {
    if (!std::isfinite(v))
        throw std::overflow_error("Non-finite energy or capacity");
    return v;
}
template <class C> C number(Real x) {
    static_assert(std::is_signed_v<C> && std::is_arithmetic_v<C>);
    checked(x);
    if constexpr (std::is_integral_v<C>) {
        if (x != std::trunc(x))
            throw std::domain_error("Nonintegral value for an integer capacity");
        const auto limit = std::ldexp(
            Real(1), std::min(std::numeric_limits<C>::digits, std::numeric_limits<Real>::digits));
        if (std::abs(x) >= limit)
            throw std::overflow_error("Integer capacity overflow");
    } else if (std::abs(x) > std::numeric_limits<C>::max() || (x != 0 && static_cast<C>(x) == 0))
        throw std::overflow_error("Floating capacity out of range");
    return static_cast<C>(x);
}
enum class Engine { BK, MBK, MBKR, LiuSun, EIBFS, GridCut };
inline Engine engine(const std::string& name) {
    if (name == "bk")
        return Engine::BK;
    if (name == "mbk")
        return Engine::MBK;
    if (name == "mbk-r")
        return Engine::MBKR;
    if (name == "liu-sun")
        return Engine::LiuSun;
    if (name == "eibfs-i-nr")
        return Engine::EIBFS;
    if (name == "grid-cut")
        return Engine::GridCut;
    throw std::invalid_argument("Unknown max-flow engine: " + name);
}
struct FlowOptions {
    Engine engine = Engine::MBK;
    int threads = 1;
    int blocks = 16;
    std::array<int, 3> shape{0, 0, 0};
    int neighbors = 0;
};
struct Cut {
    std::vector<unsigned char> sink;
    Real value = 0;
};
template <class C> struct Network {
    struct Edge {
        int u, v;
        C uv, vu;
    };
    std::vector<C> balance;
    std::vector<Edge> edges;
    Real offset = 0;
    explicit Network(int n = 0) {
        require(n >= 0, "Negative vertex count");
        balance.resize(n);
    }
    int size() const { return index_of_size(balance.size()); }
    int node() {
        int p = size();
        balance.push_back(0);
        return p;
    }
    void vertex(int p) const {
        if (p < 0 || p >= size())
            throw std::out_of_range("Vertex outside network");
    }
    void terminals(int p, Real source, Real sink) {
        vertex(p);
        require(source >= 0 && sink >= 0, "Negative terminal capacity");
        C a = number<C>(source), b = number<C>(sink);
        Real old = balance[p];
        Real s = std::max(old, Real(0)) + a, t = std::max(-old, Real(0)) + b;
        balance[p] = number<C>(s - t);
        offset = checked(offset + std::min(s, t));
    }
    void edge(int p, int q, Real forward, Real backward = 0) {
        vertex(p);
        vertex(q);
        if (p == q || !(forward >= 0 && backward >= 0))
            throw std::invalid_argument("Invalid edge");
        if (forward == 0 && backward == 0)
            return;
        if (edges.size() >= std::size_t((INT32_MAX - 2) / 2))
            throw std::length_error("Too many residual arcs");
        number<C>(forward + backward);
        edges.push_back({p, q, number<C>(forward), number<C>(backward)});
    }
    Real cost(const std::vector<unsigned char>& bits) const {
        require(bits.size() == balance.size(), "Invalid cut size");
        Real v = offset;
        for (int p = 0; p < size(); p++) {
            Real b = balance[p];
            v += std::max(Real(0), bits[p] ? b : -b);
        }
        for (const auto& e : edges)
            if (bits[e.u] != bits[e.v])
                v += bits[e.u] ? e.vu : e.uv;
        return checked(v);
    }
};
namespace detail {
template <class C> struct Indexed {
    using Id = int;
    static constexpr int none = -1;
    struct Arc {
        int to, next;
        C cap;
    };
    std::vector<int> head;
    std::vector<Arc> arcs;
    explicit Indexed(const Network<C>& g) : head(g.size(), none) {
        arcs.reserve(2 * g.edges.size());
        for (const auto& e : g.edges) {
            append(e.u, e.v, e.uv);
            append(e.v, e.u, e.vu);
        }
    }
    void append(int p, int q, C w) {
        int i = index_of_size(arcs.size());
        arcs.push_back({q, head[p], w});
        head[p] = i;
    }
    int to(int i) const { return arcs[i].to; }
    int rev(int i) const { return i ^ 1; }
    C& cap(int i) { return arcs[i].cap; }
    template <class F> void scan(int p, F f) const {
        for (int i = head[p]; i != none; i = arcs[i].next)
            if (!f(i))
                break;
    }
};
template <class C> struct Pointers {
    struct Arc {
        int to;
        C cap;
        Arc *next, *reverse;
    };
    using Id = Arc*;
    static constexpr Id none = nullptr;
    std::vector<Id> head;
    std::vector<Arc> arcs;
    explicit Pointers(const Network<C>& g) : head(g.size()), arcs(2 * g.edges.size()) {
        int i = 0;
        for (const auto& e : g.edges) {
            Id a = &arcs[i], b = a + 1;
            i += 2;
            *a = {e.v, e.uv, head[e.u], b};
            *b = {e.u, e.vu, head[e.v], a};
            head[e.u] = a;
            head[e.v] = b;
        }
    }
    Pointers(const Pointers&) = delete;
    int to(Id i) const { return i->to; }
    Id rev(Id i) const { return i->reverse; }
    C& cap(Id i) { return i->cap; }
    template <class F> void scan(int p, F f) const {
        for (Id a = head[p]; a; a = a->next)
            if (!f(a))
                break;
    }
};
template <class C> struct Packed {
    struct Arc {
        int to, reverse;
        C cap;
    };
    using Id = int;
    static constexpr int none = -1;
    std::vector<int> start;
    std::vector<Arc> arcs;
    explicit Packed(const Network<C>& g) : start(g.size() + 1), arcs(2 * g.edges.size()) {
        for (auto& e : g.edges) {
            ++start[e.u + 1];
            ++start[e.v + 1];
        }
        for (int p = 0; p < g.size(); ++p)
            start[p + 1] += start[p];
        auto pos = start;
        for (auto& e : g.edges) {
            int a = pos[e.u]++, b = pos[e.v]++;
            arcs[a] = {e.v, b, e.uv};
            arcs[b] = {e.u, a, e.vu};
        }
    }
    int to(int i) const { return arcs[i].to; }
    int rev(int i) const { return arcs[i].reverse; }
    C& cap(int i) { return arcs[i].cap; }
    template <class F> void scan(int p, F f) const {
        for (int i = start[p]; i < start[p + 1]; ++i)
            if (!f(i))
                break;
    }
};
// Implicit targets for local arcs. Auxiliary and long-range arcs use a sparse list.
template <class C> struct Grid {
    using Id = int;
    static constexpr int none = -1;
    int n = 0, d = 0, base = 0;
    std::vector<C> residual;
    std::vector<int> step;
    std::vector<uint32_t> mask;
    struct Extra {
        int to, next;
        C cap;
    };
    std::vector<Extra> extra;
    std::vector<int> head;
    explicit Grid(const Network<C>& g, const FlowOptions& o) : head(g.size(), -1) {
        auto [x, y, z] = o.shape;
        require(x > 0 && y > 0 && z > 0 && Real(x) * y * z <= g.size(),
                "grid-cut needs a valid shape");
        n = x * y * z;
        const int k = o.neighbors ? o.neighbors : (z == 1 ? 4 : 6);
        require(z == 1 ? (k == 4 || k == 8) : (k == 6 || k == 18 || k == 26),
                "Invalid grid connectivity");
        const int radius = (k == 4 || k == 6) ? 1 : (k == 18 ? 2 : 3);
        for (int dz = 0; dz <= (z > 1); dz++)
            for (int dy = -1; dy <= 1; dy++)
                for (int dx = -1; dx <= 1; dx++) {
                    if (!dz && (dy < 0 || (!dy && dx <= 0)))
                        continue;
                    if (std::abs(dx) + std::abs(dy) + dz > radius)
                        continue;
                    int delta = dx + dy * x + dz * x * y;
                    if (delta <= 0 || std::find(step.begin(), step.end(), delta) != step.end())
                        continue;
                    step.push_back(delta);
                    step.push_back(-delta);
                }
        d = index_of_size(step.size());
        base = index_of_size(std::size_t(n) * d);
        residual.resize(base);
        mask.resize(n);
        for (const auto& e : g.edges) {
            int slot = -1;
            if (e.u < n && e.v < n) {
                for (int j = 0; j < d; ++j)
                    if (step[j] == e.v - e.u) {
                        slot = j;
                        break;
                    }
            }
            if (slot >= 0 && !(mask[e.u] & (1u << slot))) {
                mask[e.u] |= 1u << slot;
                mask[e.v] |= 1u << (slot ^ 1);
                residual[e.u * d + slot] = e.uv;
                residual[e.v * d + (slot ^ 1)] = e.vu;
            } else {
                index_of_size(std::size_t(base) + extra.size() + 2);
                append(e.u, e.v, e.uv);
                append(e.v, e.u, e.vu);
            }
        }
    }
    void append(int p, int q, C w) {
        int i = index_of_size(extra.size());
        extra.push_back({q, head[p], w});
        head[p] = i;
    }
    int to(int a) const { return a < base ? a / d + step[a % d] : extra[a - base].to; }
    int rev(int a) const { return a < base ? to(a) * d + ((a % d) ^ 1) : (a ^ 1); }
    C& cap(int a) { return a < base ? residual[a] : extra[a - base].cap; }
    template <class F> void scan(int p, F f) const {
        if (p < n)
            for (int j = 0; j < d; j++)
                if ((mask[p] & (1u << j)) && !f(p * d + j))
                    return;
        for (int i = head[p]; i != -1; i = extra[i].next)
            if (!f(i + base))
                break;
    }
};
} // namespace detail
} // namespace gems
