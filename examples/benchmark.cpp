#include <gems/gems.hpp>
#include <chrono>
#include <iostream>
#include <random>

// Small end-to-end binary Potts benchmark. Build once and share the costs.
int main(int argc, char** argv) {
    const int side = argc > 1 ? std::stoi(argv[1]) : 128;
    const int z = argc > 2 ? std::stoi(argv[2]) : 1;
    const int k = argc > 3 ? std::stoi(argv[3]) : 0;
    gems::require(side >= 2 && z >= 1 && double(side) * side * z <= 10000000,
                  "Invalid benchmark size");
    gems::GridShape grid({side, side, z}, k);
    const int n = side * side * z;
    std::mt19937 rng(120);
    gems::Energy<int> model(n, 2);
    std::vector<int> costs(2 * n);
    model.pairs.reserve(grid.pair_count());
    grid.for_each_pair([&](int p, int q) { model.pairs.push_back({p, q}); });
    for (int p = 0; p < n; p++) {
        int x = p % side;
        int a = (x % 16 < 8) ^ (rng() % 10 < 2);
        costs[2 * p + a] = 2 + int(rng() % 11);
    }
    model.set_unary(std::move(costs));
    model.pairwise = [](int, int a, int b) { return 3 * (a != b); };
    gems::Options o;
    o.move = gems::Move::Binary;
    double ref = -1;
    std::cout << "engine,sites,pairs,threads,median_ms,energy\n";
    for (auto name : {"bk", "mbk", "mbk-r", "liu-sun", "eibfs-i-nr", "grid-cut"}) {
        auto id = gems::engine(name);
        int threads = id == gems::Engine::LiuSun || id == gems::Engine::GridCut ? 4 : 1;
        o.flow = {id, threads, 16, {side, side, z}, k};
        std::vector<double> times;
        for (int r = 0; r <= 5; ++r) {
            auto begin = std::chrono::steady_clock::now();
            auto out = gems::minimize(model, o);
            double ms =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - begin)
                    .count();
            if (ref < 0)
                ref = double(out.energy);
            if (out.energy != ref)
                throw std::runtime_error("Mismatching optimal costs");
            if (r)
                times.push_back(ms);
        }
        std::sort(times.begin(), times.end());
        std::cout << name << ',' << n << ',' << model.pairs.size() << ',' << threads << ','
                  << times[2] << ',' << ref << std::endl;
    }
}
