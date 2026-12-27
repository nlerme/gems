// SPDX-License-Identifier: MIT
#pragma once
#include "bk.hpp"

namespace gems {
namespace detail {
// Bidirectional, level-synchronous excess IBFS, with insertion-order adjacency.
// Root capacities are stored as signed balances, so no terminal arcs are needed.
template <class C> class ExcessBFS : public Residual<C, Indexed<C>> {
    using Base = Residual<C, Indexed<C>>;
    using Base::b;
    using Base::g;
    struct Vertex {
        int tree = 0, level = 0, parent = -1;
    };
    std::vector<Vertex> v;
    std::vector<int> front[2];
    int depth[2] = {0, 0};
    std::deque<int> orphan;
    std::vector<int> pending;
    int orient(int a, int s) const { return s > 0 ? a : a ^ 1; }
    void root(int p, int side) {
        int k = side < 0;
        v[p] = {side, depth[k], -1};
        front[k].push_back(p);
    }
    void lose(int p) {
        if (v[p].parent != -2) {
            v[p].parent = -2;
            orphan.push_back(p);
        }
    }
    void repair() {
        while (!orphan.empty()) {
            int p = orphan.front();
            orphan.pop_front();
            auto& x = v[p];
            int side = x.tree, k = side < 0;
            int edge = -1, best = depth[k];
            g.scan(p, [&](int a) {
                int q = g.to(a);
                if (v[q].tree == side && v[q].level < best && g.cap(orient(a, -side)) > 0) {
                    edge = a;
                    best = v[q].level;
                }
                return best + 1 != x.level;
            });
            if (edge >= 0 && best + 1 == x.level) {
                x.parent = edge;
                continue;
            }
            g.scan(p, [&](int a) {
                int q = g.to(a);
                if (v[q].parent == (a ^ 1))
                    lose(q);
                return true;
            });
            if (edge >= 0) {
                x.level = best + 1;
                x.parent = edge;
                if (x.level == depth[k])
                    front[k].push_back(p);
            } else {
                x = Vertex{};
                if (b[p])
                    root(p, b[p] > 0 ? 1 : -1);
            }
        }
    }
    // Drain excess in the sink forest, or a deficit in the source forest.
    void drain(int start, int side) {
        pending.push_back(start);
        while (!pending.empty()) {
            int p = pending.back();
            pending.pop_back();
            while (v[p].tree == side && side * b[p] < 0) {
                int a = v[p].parent;
                if (a < 0) {
                    lose(p);
                    pending.push_back(p);
                    break;
                }
                int q = g.to(a), e = orient(a, -side);
                C w = std::min(C(std::abs(b[p])), g.cap(e));
                this->push(e, w);
                b[p] += side * w;
                b[q] -= side * w;
                if (!g.cap(e)) {
                    lose(p);
                    if (b[p])
                        pending.push_back(p);
                }
                if (v[q].parent == -1 && side * b[q] <= 0) {
                    lose(q);
                    if (b[q])
                        pending.push_back(q);
                    break;
                }
                p = q;
            }
            if (v[p].tree == side && v[p].parent == -1 && !b[p])
                lose(p);
            repair();
        }
    }
    C allowance(int p, C w) {
        C path = w;
        while (v[p].parent >= 0) {
            int a = v[p].parent;
            path = std::min(path, g.cap(orient(a, -v[p].tree)));
            p = g.to(a);
        }
        // A newly formed root may not discharge beyond its path bottleneck.
        return std::min(v[p].level ? path : w, C(std::abs(b[p])));
    }
    void connect(int p, int q, int a) {
        int side = v[p].tree;
        C w = allowance(p, allowance(q, g.cap(a)));
        if (!(w > 0))
            throw std::logic_error("Invalid excess path");
        this->push(a, w);
        b[p] -= side * w;
        b[q] += side * w;
        drain(p, side);
        drain(q, -side);
    }

  public:
    ExcessBFS(Indexed<C>& graph, std::vector<C>& balance)
        : Base{graph, balance}, v(balance.size()) {
        for (int p = 0; p < int(b.size()); p++)
            if (b[p])
                root(p, b[p] > 0 ? 1 : -1);
    }
    void solve() {
        for (int k = 0; !front[0].empty() && !front[1].empty(); k ^= 1) {
            auto active = std::move(front[k]);
            front[k].clear();
            int level = depth[k]++, side = k ? -1 : 1;
            for (int p : active) {
                if (v[p].tree != side || v[p].level != level)
                    continue;
                g.scan(p, [&](int a) {
                    int q = g.to(a), e = orient(a, side);
                    while (g.cap(e) > 0 && v[q].tree == -side) {
                        connect(p, q, e);
                        if (v[p].tree != side || v[p].level != level)
                            return false;
                    }
                    if (g.cap(e) > 0 && !v[q].tree) {
                        v[q] = {side, level + 1, a ^ 1};
                        front[k].push_back(q);
                    }
                    return true;
                });
            }
        }
    }
};
} // namespace detail
} // namespace gems

namespace gems {
template <class C> Cut maxflow(const Network<C>& net, FlowOptions options = {}) {
    using namespace detail;
    require(options.threads > 0 && options.threads <= 1024 && options.blocks > 0 &&
                options.blocks <= 65536,
            "Invalid thread or block count");
    switch (options.engine) {
    case Engine::BK: {
        Pointers<C> g(net);
        return trees(net, g, options, false);
    }
    case Engine::MBK:
    case Engine::LiuSun: {
        Indexed<C> g(net);
        return trees(net, g, options, options.engine == Engine::LiuSun);
    }
    case Engine::MBKR: {
        Packed<C> g(net);
        return trees(net, g, options, false);
    }
    case Engine::GridCut: {
        Grid<C> g(net, options);
        return trees(net, g, options, options.threads > 1);
    }
    case Engine::EIBFS: {
        Indexed<C> g(net);
        auto balance = net.balance;
        ExcessBFS<C> search(g, balance);
        search.solve();
        return search.cut(net);
    }
    }
    throw std::invalid_argument("Invalid engine");
}
} // namespace gems
