#include <gems/gems.hpp>
#include <iostream>
#include <random>
#include <set>
using namespace gems;
namespace {
int checks = 0;
void check(bool ok, const char* why) {
    ++checks;
    if (!ok)
        throw std::runtime_error(why);
}
template <class F> void rejects(F f) {
    try {
        f();
    } catch (const std::exception&) {
        check(true, "");
        return;
    }
    throw std::runtime_error("Expected a rejection");
}
const Engine engines[] = {Engine::BK,     Engine::MBK,   Engine::MBKR,
                          Engine::LiuSun, Engine::EIBFS, Engine::GridCut};
template <class C> void flow_test() {
    std::mt19937 rng(102);
    for (int it = 0; it < 140; it++) {
        int n = 2 + rng() % 8;
        Network<C> net(n);
        auto weight = [&]() { return (rng() % 40) / (std::is_integral<C>::value ? 1. : 10.); };
        for (int p = 0; p < n; p++) {
            auto s = weight(), t = weight();
            net.terminals(p, s, t);
            net.terminals(p, 1, 1);
            for (int j = 0; j < 4; j++) {
                int q = rng() % n;
                if (q != p) {
                    auto a = weight(), b = weight();
                    net.edge(p, q, a, b);
                }
            }
        }
        Real best = 1e30L;
        std::vector<unsigned char> u(n);
        for (int mask = 0; mask < (1 << n); mask++) {
            for (int p = 0; p < n; p++)
                u[p] = (mask >> p) & 1;
            best = std::min(best, net.cost(u));
        }
        for (auto id : engines) {
            auto cut = maxflow(net, {id, it < 10 ? 3 : 1, 4, {1, n}, 1});
            check(std::abs(cut.value - best) < 1e-4L, "Network differs from enumeration");
        }
    }
}
template <class C> Real exhaustive(const Energy<C>& e, const Domains& d) {
    Labels u(e.n);
    Real best = 1e30L;
    std::function<void(int)> visit = [&](int p) {
        if (p == e.n) {
            best = std::min(best, e.evaluate(u));
            return;
        }
        for (int i = 0; i < d.size(p); i++) {
            u[p] = d(p, i);
            visit(p + 1);
        }
    };
    visit(0);
    return best;
}
void terms() {
    std::mt19937 rng(127);
    for (int c : {-4, 0, 4})
        for (int rep = 0; rep < 60; rep++) {
            Energy<int> e(3, 2);
            std::vector<int> D(6);
            for (int& x : D)
                x = int(rng() % 17) - 8;
            e.set_unary(D);
            std::vector<int> M;
            for (int x = 0; x < 8; x++) {
                int a = x & 1, b = (x >> 1) & 1, k = x >> 2;
                M.push_back(-3 + 2 * a - b + 3 * k - 4 * a * b - 6 * b * k - 5 * a * k +
                            c * a * b * k);
            }
            e.set_triples({{0, 1, 2}}, M);
            Domains d;
            d.add({0, 1});
            d.add({0, 1});
            d.add({0, 1});
            auto best = exhaustive(e, d);
            for (auto id : engines) {
                Options o;
                o.flow = {id, 1, 3, {3, 1}, 0};
                o.move = Move::Binary;
                check(minimize(e, o).energy == best, "Ternary optimum mismatch");
            }
        }
    Energy<int> e(3, 2);
    e.set_triples({{0, 1, 2}}, {0, 0, 0, 0, 0, 0, 0, 4});
    rejects([&]() { minimize(e); });
    e.triples.clear();
    e.set_pairs({{0, 1}}, {0, 0, 0, 1});
    rejects([&]() { minimize(e); });
    e.pairs = {{1, 1}};
    rejects([&]() { minimize(e); });
}
void moves() {
    Energy<int> e(5, 5);
    e.pairs = {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}};
    e.unary = [](int p, int a) { return (p - a) * (p - a) - 3; };
    e.pairwise = [](int i, int a, int b) { return (i + 1) * std::abs(a - b); };
    Options o;
    o.initial = {2, 0, 1, 4, 0};
    o.width = 3;
    o.proposal = {0, 4, 2, 1, 1};
    o.custom = [](const Labels& u, int step) {
        Domains d;
        for (int a : u) {
            if (a == step)
                d.add({a});
            else
                d.add({a, step});
        }
        return d;
    };
    o.steps = 5;
    for (auto m : {Move::Expansion, Move::Swap, Move::Jump, Move::Reverse, Move::Shrink,
                   Move::RangeSwap, Move::RangeExpansion, Move::Extended, Move::Ordered,
                   Move::Fusion, Move::Initial, Move::Custom}) {
        o.move = m;
        if (m == Move::Initial)
            o.proposal = e.wta();
        for (auto s : schedule(e.L, o)) {
            auto d = choices(o.initial, e.L, o, s);
            auto best = exhaustive(e, d);
            for (auto id : engines) {
                auto v = restrict_move(e, o.initial, d, {id, 1, 3, {5, 1}, 0});
                check(e.evaluate(v.labels) == best, "Restricted TV mismatch");
            }
        }
        auto r = minimize(e, o);
        check(r.converged && r.energy <= e.evaluate(o.initial), "Cycle termination failed");
        check(std::is_sorted(r.history.rbegin(), r.history.rend()), "Nonmonotone history");
        o.order = Order::Shuffle;
        auto a = minimize(e, o);
        auto b = minimize(e, o);
        check(a.labels == b.labels, "Nonreproducible order");
        o.order = Order::Forward;
    }
    e.pairwise = [](int, int a, int b) { return a == b ? 0 : 3; };
    for (auto m : {Move::Expansion, Move::Swap, Move::Shrink}) {
        o.move = m;
        for (auto step : schedule(e.L, o)) {
            auto d = choices(o.initial, e.L, o, step);
            auto v = restrict_move(e, o.initial, d);
            check(e.evaluate(v.labels) == exhaustive(e, d), "Potts move mismatch");
        }
    }
    e.pairwise = [](int, int a, int b) { return std::min(2, std::abs(a - b)); };
    o.move = Move::RangeExpansion;
    auto r = minimize(e, o);
    check(r.bounded > 0 && r.energy <= e.evaluate(o.initial), "Expansion upper bound");
    o.move = Move::Extended;
    e.majorant = [](int, int a, int b) { return std::abs(a - b); };
    check(minimize(e, o).bounded > 0, "Extended upper bound");
    e.majorant = [](int, int, int) { return -1; };
    rejects([&]() { minimize(e, o); });
    o.move = Move::Custom;
    o.custom = [](const Labels&, int) { return Domains{}; };
    rejects([&]() { minimize(e, o); });
}
void grids() {
    for (const Labels& shape : std::vector<Labels>{
             {1, 1}, {3, 4}, {3, 4, 3}, {2, 3, 2, 2}, {2, 1, 3, 2, 1, 2}, {2, 2, 2, 2, 2, 2}}) {
        for (int level : {0, 1, 2, 3}) {
            GridShape grid(shape, level);
            Network<int> g(grid.sites());
            std::set<std::array<int, 2>> emitted;
            grid.for_each_pair([&](int p, int q) {
                check(p < q && emitted.insert({p, q}).second, "Repeated grid pair");
                g.edge(p, q, 5, 7);
            });
            check(grid.pair_count() == int(emitted.size()), "Grid pair count");
            for (int p = 0; p < g.size(); p++) {
                g.terminals(p, (p * 13) % 31, (p * 17) % 47);
                // Independent predicate: all dimensions here are <= 4.
                for (int q = p + 1; q < g.size(); ++q) {
                    int a = p, b = q, sum = 0, radius = 0;
                    bool even = true, multiple3 = true;
                    for (int extent : shape) {
                        int diff = std::abs(a % extent - b % extent);
                        a /= extent;
                        b /= extent;
                        sum += diff;
                        radius = std::max(radius, diff);
                        even &= diff % 2 == 0;
                        multiple3 &= diff % 3 == 0;
                    }
                    bool expected = level == 0 ? sum == 1 : radius <= level && !even && !multiple3;
                    check(bool(emitted.erase({p, q})) == expected, "Wrong N-D adjacency");
                }
            }
            check(emitted.empty(), "Invalid endpoint");
            auto best = maxflow(g).value;
            for (auto id : engines)
                check(maxflow(g, {id, 4, 7, shape, level}).value == best, "Grid cut mismatch");
        }
    }
    rejects([]() { GridShape({2}, 0); });
    rejects([]() { GridShape({2, 3}, -1); });
    rejects([]() { GridShape({2, 0}, 1); });
    rejects([]() { GridShape({INT32_MAX, 3}, 0); });
}

void asymmetric_pairs() {
    // Pin each binary assignment with unaries, then compare the four costs.
    Energy<int> e(2, 2);
    e.set_pairs({{0, 1}}, {2, 6, 3, 0});
    Options o;
    o.move = Move::Binary;
    for (int a : {0, 1})
        for (int b : {0, 1}) {
            e.set_unary({20 * a, 20 * (1 - a), 20 * b, 20 * (1 - b)});
            o.initial = {1 - a, 1 - b};
            for (auto id : engines) {
                o.flow = {id, 1, 1, {1, 2}, 0};
                auto r = minimize(e, o);
                check(r.labels == Labels{a, b} && r.energy == e.pairwise(0, a, b), "Directed pair");
            }
        }
    // A wide range of unary biases makes an incorrect linear correction observable.
    for (int x = -7; x <= 7; ++x)
        for (int y = -7; y <= 7; ++y) {
            e.set_unary({0, x, 0, y});
            auto r = minimize(e, o);
            check(r.energy == exhaustive(e, choices(o.initial, 2, o, {})), "Wrong unary shift");
        }
}
void misc() {
    rejects([]() { number<int>(.5); });
    rejects([]() { number<int>(3e10); });
    rejects([]() { number<double>(NAN); });
    rejects([]() { engine("invalid"); });
    rejects([]() {
        Network<int> g(2);
        g.edge(0, 1, INT32_MAX, 1);
    });
    rejects([]() {
        Energy<int> e(2, 2);
        e.set_unary({0, 1, 2});
    });
    Network<int64_t> g(2);
    g.edge(0, 1, 5000000000LL);
    g.terminals(0, 6000000000LL, 0);
    g.terminals(1, 0, 7000000000LL);
    for (auto id : engines)
        check(maxflow(g, {id, 1, 2, {2, 1}, 0}).value == 5000000000LL, "64-bit flow");
    Energy<double> e(3, 3);
    e.unary = [](int p, int a) { return double((a - p) * (a - p)); };
    e.triples = {{0, 1, 2}};
    e.ternary = [](int, int a, int b, int c) { return -a * b * c * 0.25; };
    Domains all;
    for (int i = 0; i < 3; i++)
        all.add({0, 1, 2});
    Options o;
    o.move = Move::Ordered;
    check(minimize(e, o).energy == exhaustive(e, all), "Ordered ternary");
}
} // namespace
int main() {
    try {
        flow_test<int32_t>();
        flow_test<int64_t>();
        flow_test<float>();
        flow_test<double>();
        terms();
        moves();
        grids();
        asymmetric_pairs();
        misc();
        std::cout << checks << " checks passed\n";
    } catch (const std::exception& ex) {
        std::cerr << "After " << checks << " checks: " << ex.what() << '\n';
        return 1;
    }
}
