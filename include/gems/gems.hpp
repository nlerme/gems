// SPDX-License-Identifier: MIT
#pragma once
#include "energy.hpp"
#include <random>

namespace gems {
constexpr char version[] = "0.1.3";
enum class Move {
    Binary,
    Expansion,
    Swap,
    Jump,
    Reverse,
    Shrink,
    RangeSwap,
    RangeExpansion,
    Extended,
    Ordered,
    Fusion,
    Initial,
    Custom
};
inline Move move_type(const std::string& name) {
    if (name == "binary")
        return Move::Binary;
    if (name == "expansion" || name == "alpha-expansion")
        return Move::Expansion;
    if (name == "swap" || name == "alpha-beta-swap")
        return Move::Swap;
    if (name == "jump" || name == "k-jump")
        return Move::Jump;
    if (name == "reverse" || name == "reverse-jump")
        return Move::Reverse;
    if (name == "shrink" || name == "alpha-expansion-beta-shrink")
        return Move::Shrink;
    if (name == "range-swap")
        return Move::RangeSwap;
    if (name == "range-expansion")
        return Move::RangeExpansion;
    if (name == "extended-range")
        return Move::Extended;
    if (name == "ordered" || name == "ishikawa")
        return Move::Ordered;
    if (name == "fusion")
        return Move::Fusion;
    if (name == "initial")
        return Move::Initial;
    if (name == "custom")
        return Move::Custom;
    throw std::invalid_argument("Unknown move: " + name);
}
enum class Order { Forward, Backward, Shuffle };
struct Options {
    FlowOptions flow;
    Move move = Move::Expansion;
    Order order = Order::Forward;
    int width = 2, padding = 1, jump = 0, max_cycles = 0, steps = 1;
    unsigned seed = 120;
    Labels initial, proposal;
    // The returned domain at each site must include its current label.
    std::function<Domains(const Labels&, int)> custom;
};
struct Result {
    Labels labels;
    Real energy = 0;
    int cycles = 0;
    std::uint64_t attempts = 0, accepted = 0, bounded = 0;
    bool converged = false;
    std::vector<Real> history;
};
struct Step {
    int a = 0, b = 0;
};
inline std::vector<Step> schedule(int L, const Options& o) {
    std::vector<Step> seq;
    auto add = [&](int a, int b = 0) { seq.push_back({a, b}); };
    switch (o.move) {
    case Move::Binary:
        require(L == 2, "Binary optimization requires two labels");
        add(0);
        break;
    case Move::Expansion:
        for (int a = 0; a < L; a++)
            add(a);
        break;
    case Move::Swap:
        for (int a = 0; a < L; a++)
            for (int b = a + 1; b < L; b++)
                add(a, b);
        break;
    case Move::Shrink:
        for (int b = 0; b < L; b++)
            for (int a = 0; a < L; a++)
                add(a, b);
        break;
    case Move::Jump:
        require(o.jump >= 0 && o.jump < L, "Invalid jump amplitude");
        for (int k = 1; k < L; k++)
            if (!o.jump || o.jump == k) {
                add(k);
                add(-k);
            }
        break;
    case Move::Reverse:
        for (int k = 1; k < 2 * L - 2; k++)
            add(k);
        break;
    case Move::RangeSwap:
    case Move::RangeExpansion:
    case Move::Extended:
        require(o.width >= 2 && o.width <= L && o.padding >= 0, "Invalid width or padding");
        for (int a = 0; a <= L - o.width; a++)
            add(a, a + o.width - 1);
        break;
    case Move::Custom:
        require(bool(o.custom) && o.steps > 0, "Custom move needs a callback and positive steps");
        for (int i = 0; i < o.steps; i++)
            add(i);
        break;
    default:
        add(0);
    }
    if (o.order == Order::Backward)
        std::reverse(seq.begin(), seq.end());
    return seq;
}
inline Domains choices(const Labels& u, int L, const Options& o, Step step) {
    if (o.move == Move::Custom)
        return o.custom(u, step.a);
    Domains d(index_of_size(u.size()));
    const int a = step.a, b = step.b;
    for (int p = 0; p < int(u.size()); p++) {
        int x = u[p], y = x;
        auto ordered_pair = [&](int q) {
            if (q == x || q < 0 || q >= L)
                d.add({x});
            else
                d.add({std::min(q, x), std::max(q, x)});
        };
        switch (o.move) {
        case Move::Binary:
            d.add({0, 1});
            continue;
        case Move::Ordered:
            for (int i = 0; i < L; i++)
                d.data.push_back(i);
            d.finish();
            continue;
        case Move::Expansion:
        case Move::Shrink:
            if (x != a)
                d.add({x, a});
            else if (o.move == Move::Shrink && a != b)
                d.add({b, a});
            else
                d.add({a});
            continue;
        case Move::Swap:
            y = x == a ? b : (x == b ? a : x);
            break;
        case Move::Jump:
            y = x + a;
            break;
        case Move::Reverse:
            y = a - x;
            break;
        case Move::Initial:
        case Move::Fusion:
            y = o.proposal.at(p);
            break;
        case Move::RangeSwap:
        case Move::RangeExpansion:
        case Move::Extended: {
            if (o.move != Move::RangeExpansion && (x < a || x > b)) {
                d.add({x});
                continue;
            }
            int pad = o.move == Move::Extended ? std::min(L, o.padding) : 0;
            int lo = std::max(0, a - pad), hi = std::min(L - 1, b + pad);
            if (x < lo)
                d.data.push_back(x);
            for (int i = lo; i <= hi; i++)
                d.data.push_back(i);
            if (x > hi)
                d.data.push_back(x);
            d.finish();
            continue;
        }
        default:
            throw std::invalid_argument("Invalid move");
        }
        ordered_pair(y);
    }
    return d;
}
template <class C> Result minimize(const Energy<C>& e, Options o = {}) {
    e.validate();
    require(o.max_cycles >= 0, "Invalid cycle limit");
    Result r;
    r.labels = o.initial.empty() ? e.wta() : o.initial;
    r.energy = e.evaluate(r.labels);
    r.history.push_back(r.energy);
    if (o.move == Move::Initial)
        o.proposal = e.wta();
    if (o.move == Move::Fusion || o.move == Move::Initial)
        e.labels(o.proposal);
    auto seq = schedule(e.L, o);
    std::mt19937 rng(o.seed);
    Bound bound = o.move == Move::RangeExpansion ? Bound::Expansion
                  : o.move == Move::Extended     ? Bound::Extended
                                                 : Bound::Exact;
    while (true) {
        ++r.cycles;
        auto before = r.accepted;
        if (o.order == Order::Shuffle)
            std::shuffle(seq.begin(), seq.end(), rng);
        for (auto step : seq) {
            auto d = choices(r.labels, e.L, o, step);
            auto v = detail::Reduction<C>(e, r.labels, d, bound).solve(o.flow);
            ++r.attempts;
            r.bounded += v.bounded;
            if (v.labels == r.labels)
                continue;
            Real cost = e.evaluate(v.labels);
            if (cost < r.energy) {
                ++r.accepted;
                r.energy = cost;
                r.labels = std::move(v.labels);
            }
        }
        r.history.push_back(r.energy);
        if (before == r.accepted || o.move == Move::Binary || o.move == Move::Ordered) {
            r.converged = true;
            break;
        }
        if (o.max_cycles == r.cycles)
            break;
    }
    return r;
}
} // namespace gems
