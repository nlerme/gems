#include <gems/gems.hpp>
#include <iostream>

int main() {
    gems::Energy<int> model(5, 4);
    const int data[] = {0, 0, 3, 0, 1};
    model.unary = [&](int p, int a) { return std::abs(data[p] - a); };
    for (int p = 1; p < model.n; ++p)
        model.pairs.push_back({p - 1, p});
    model.pairwise = [](int, int a, int b) { return std::abs(a - b); };
    gems::Options options;
    options.move = gems::Move::Ordered;
    options.flow.engine = gems::Engine::MBK;
    const auto result = gems::minimize(model, options);
    for (int a : result.labels)
        std::cout << a << ' ';
    std::cout << "\nEnergy = " << result.energy << '\n';
    return result.energy == 4 ? 0 : 1;
}
