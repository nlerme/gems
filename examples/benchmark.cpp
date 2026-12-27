#include <gems/gems.hpp>
#include <chrono>
#include <iostream>
#include <random>

// Small end-to-end binary Potts benchmark. Build once and share the costs.
int main(int argc, char** argv) {
    const int side = argc > 1 ? std::stoi(argv[1]) : 128;
    const int z = argc > 2 ? std::stoi(argv[2]) : 1;
    const int k = argc > 3 ? std::stoi(argv[3]) : (z == 1 ? 4 : 6);
    gems::require(side >= 2 && z >= 1 && double(side) * side * z <= 10000000,
                  "Invalid benchmark size");
    gems::require(z == 1 ? (k == 4 || k == 8) : (k == 6 || k == 18 || k == 26),
                  "Invalid neighborhood");
    const int n = side * side * z;
    std::mt19937 rng(120);
    gems::Energy<int> model(n, 2);
    std::vector<int> costs(2 * n);
    const int limit = k == 4 || k == 6 ? 1 : k == 18 ? 2 : 3;
    for (int p = 0; p < n; p++) {
        int x = p % side, y = p / side % side, d = p / (side * side);
        int a = (x % 16 < 8) ^ (rng() % 10 < 2);
        costs[2 * p + a] = 2 + int(rng() % 11);
        for (int dz = 0; dz <= 1; dz++)
            for (int dy = -1; dy <= 1; dy++)
                for (int dx = -1; dx <= 1; dx++) {
                    if (x + dx < 0 || x + dx >= side || y + dy < 0 || y + dy >= side || d + dz >= z)
                        continue;
                    if (std::abs(dx) + std::abs(dy) + dz > limit)
                        continue;
                    int q = p + dx + side * (dy + side * dz);
                    if (q > p)
                        model.pairs.push_back({p, q});
                }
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
