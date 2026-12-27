// SPDX-License-Identifier: MIT
#pragma once
#include "network.hpp"
#include <deque>
#include <atomic>
#include <future>
#include <numeric>

namespace gems {
namespace detail {
template <class C, class Graph> struct Residual {
    using Id = typename Graph::Id;
    Graph& g;
    std::vector<C>& b;
    void push(Id a, C w) {
        g.cap(a) -= w;
        g.cap(g.rev(a)) += w;
    }
    Cut cut(const Network<C>& original) {
        Cut r{std::vector<unsigned char>(b.size(), 1), 0};
        std::vector<int> seen;
        Real scale = 0, dual = original.offset;
        for (int p = 0; p < original.size(); ++p) {
            Real initial = std::max(Real(0), Real(original.balance[p]));
            scale += initial;
            dual += initial - std::max(Real(0), Real(b[p]));
            if (b[p] > 0) {
                r.sink[p] = 0;
                seen.push_back(p);
            }
        }
        for (std::size_t k = 0; k < seen.size(); k++) {
            int p = seen[k];
            if (b[p] < 0)
                throw std::logic_error("An augmenting path remains");
            g.scan(p, [&](Id a) {
                int q = g.to(a);
                if (g.cap(a) > 0 && r.sink[q]) {
                    r.sink[q] = 0;
                    seen.push_back(q);
                }
                return true;
            });
        }
        r.value = original.cost(r.sink);
        const Real tol = 64 * Real(std::numeric_limits<C>::epsilon()) * (1 + scale);
        if (std::abs(r.value - dual) > tol)
            throw std::logic_error("Flow and cut disagree");
        return r;
    }
};

// A parent arc always points from the child to its parent, in either tree.
template <class C, class Graph> class Forest : public Residual<C, Graph> {
    using Base = Residual<C, Graph>;
    using Base::b;
    using Base::g;
    using Id = typename Graph::Id;
    static constexpr Id nil = Graph::none;
    struct Node {
        Id parent = nil;
        int8_t tree = 0;
        bool active = false, orphan = false;
        int depth = 0;
        std::uint64_t stamp = 0;
    };
    Node* nodes;
    int first, last;
    std::deque<int> active, orphans;
    std::uint64_t epoch = 1;
    Node& at(int p) { return nodes[p]; }
    bool inside(int p) const { return p >= first && p < last; }
    Id forward(Id a, int side) const { return side > 0 ? a : g.rev(a); }
    void activate(int p) {
        if (!at(p).active) {
            active.push_back(p);
            at(p).active = true;
        }
    }
    void detach(int p) {
        auto& v = at(p);
        if (!v.orphan) {
            v.orphan = true;
            v.parent = nil;
            orphans.push_back(p);
        }
    }
    int distance(int p) {
        int q = p, hops = 0;
        while (true) {
            auto& v = at(q);
            if (v.orphan)
                return -1;
            if (v.stamp == epoch) {
                hops += v.depth;
                break;
            }
            if (v.parent == nil)
                break;
            q = g.to(v.parent);
            ++hops;
        }
        int d = hops;
        while (at(p).stamp != epoch) {
            auto& v = at(p);
            v.stamp = epoch;
            v.depth = d--;
            if (v.parent == nil)
                break;
            p = g.to(v.parent);
        }
        return hops;
    }
    void adopt() {
        while (!orphans.empty()) {
            int p = orphans.front();
            orphans.pop_front();
            auto& v = at(p);
            int best = INT32_MAX;
            g.scan(p, [&](Id a) {
                int q = g.to(a);
                if (inside(q) && at(q).tree == v.tree && g.cap(forward(a, -v.tree)) > 0) {
                    int dist = distance(q);
                    if (dist >= 0 && dist < best) {
                        best = dist;
                        v.parent = a;
                    }
                }
                return best != 0;
            });
            v.orphan = false;
            if (v.parent != nil)
                continue;
            int side = v.tree;
            v.tree = 0;
            v.stamp = 0;
            g.scan(p, [&](Id a) {
                int q = g.to(a);
                if (inside(q) && at(q).tree == side) {
                    if (at(q).parent == g.rev(a))
                        detach(q);
                    if (g.cap(forward(a, -side)) > 0)
                        activate(q);
                }
                return true;
            });
        }
    }
    C limit(int p, C w) {
        int side = at(p).tree;
        while (at(p).parent != nil) {
            Id a = at(p).parent;
            w = std::min(w, g.cap(forward(a, -side)));
            p = g.to(a);
        }
        return std::min(w, C(side > 0 ? b[p] : -b[p]));
    }
    void send(int p, C w) {
        int side = at(p).tree;
        while (at(p).parent != nil) {
            Id a = at(p).parent, edge = forward(a, -side);
            this->push(edge, w);
            if (g.cap(edge) == 0)
                detach(p);
            p = g.to(a);
        }
        b[p] += side > 0 ? -w : w;
        if (!b[p])
            detach(p);
    }
    void grow(int p) {
        auto& v = at(p);
        if (!v.tree)
            return;
        g.scan(p, [&](Id a) {
            int q = g.to(a);
            if (!inside(q))
                return true;
            Id bridge = forward(a, v.tree);
            if (!g.cap(bridge))
                return true;
            if (!at(q).tree) {
                at(q).tree = v.tree;
                at(q).parent = g.rev(a);
                activate(q);
            } else if (at(q).tree != v.tree) {
                C w = limit(q, limit(p, g.cap(bridge)));
                if (!(w > 0))
                    throw std::logic_error("Broken search tree");
                this->push(bridge, w);
                send(p, w);
                send(q, w);
                ++epoch;
                adopt();
                activate(p);
                return false;
            }
            return true;
        });
    }

  public:
    using Storage = std::vector<Node>;
    Forest(Graph& graph, std::vector<C>& balance, Storage& state, int lo, int hi)
        : Base{graph, balance}, nodes(state.data()), first(lo), last(hi) {
        for (int p = lo; p < hi; p++) {
            at(p) = Node{};
            if (b[p]) {
                at(p).tree = b[p] > 0 ? 1 : -1;
                activate(p);
            }
        }
    }
    void solve() {
        while (!active.empty()) {
            int p = active.front();
            active.pop_front();
            at(p).active = false;
            grow(p);
        }
    }
};

template <class Job> void parallel_for(int count, int workers, Job job) {
    workers = std::min(count, workers);
    if (workers <= 1) {
        for (int i = 0; i < count; i++)
            job(i);
        return;
    }
    std::atomic<int> next{0};
    auto work = [&]() {
        for (int i = next++; i < count; i = next++)
            job(i);
    };
    std::vector<std::future<void>> running;
    for (int k = 1; k < workers; k++)
        running.push_back(std::async(std::launch::async, work));
    work();
    for (auto& f : running)
        f.get();
}

// Local cuts leave feasible residual flows. A merge reopens all internal boundaries.
template <class C, class Graph>
Cut trees(const Network<C>& net, Graph& g, const FlowOptions& o, bool merge) {
    using Solver = Forest<C, Graph>;
    int n = net.size();
    if (!n)
        return {{}, net.offset};
    std::vector<C> b = net.balance;
    typename Solver::Storage state(n);
    struct Block {
        int lo, hi;
    };
    std::vector<Block> blocks;
    int m = merge ? std::min(n, o.blocks) : 1;
    for (int i = 0; i < m; i++)
        blocks.push_back({int(int64_t(n) * i / m), int(int64_t(n) * (i + 1) / m)});
    auto solve = [&](Block v) { Solver(g, b, state, v.lo, v.hi).solve(); };
    parallel_for(m, o.threads, [&](int i) { solve(blocks[i]); });
    while (blocks.size() > 1) {
        // Prefer adjacent blocks with the most cut disagreements.
        std::vector<int> order(blocks.size() - 1), score(order.size());
        std::iota(order.begin(), order.end(), 0);
        for (int i : order)
            for (int p = blocks[i].lo; p < blocks[i].hi; p++)
                g.scan(p, [&](auto a) {
                    int q = g.to(a);
                    if (q >= blocks[i + 1].lo && q < blocks[i + 1].hi &&
                        state[p].tree != state[q].tree)
                        ++score[i];
                    return true;
                });
        std::stable_sort(order.begin(), order.end(),
                         [&](int i, int j) { return score[i] > score[j]; });
        std::vector<char> used(blocks.size());
        std::vector<Block> jobs, joined;
        for (int i : order)
            if (!used[i] && !used[i + 1]) {
                used[i] = used[i + 1] = 1;
                jobs.push_back({blocks[i].lo, blocks[i + 1].hi});
            }
        parallel_for(int(jobs.size()), o.threads, [&](int i) { solve(jobs[i]); });
        joined = jobs;
        for (std::size_t i = 0; i < blocks.size(); i++)
            if (!used[i])
                joined.push_back(blocks[i]);
        std::sort(joined.begin(), joined.end(),
                  [](Block lhs, Block rhs) { return lhs.lo < rhs.lo; });
        blocks.swap(joined);
    }
    return Residual<C, Graph>{g, b}.cut(net);
}
} // namespace detail
} // namespace gems
