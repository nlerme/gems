// SPDX-License-Identifier: MIT
#pragma once
#include <stdexcept>
#include <string>

namespace gems_native {
// User functions receive zero-based int indices and return one finite cost.
// Register a function by returning its address for a matching name before the throw.
using Unary = double (*)(int site, int a);
using Pair = double (*)(int factor, int a, int b);
using Triple = double (*)(int factor, int a, int b, int c);

// Resolve a nonempty MATLAB name to a user-defined unary function pointer.
inline Unary UnaryCost(const std::string& name) {
    throw std::invalid_argument("Unregistered native unary cost: " + name);
}
// Resolve a pair cost or extended-range majorant by name.
inline Pair PairCost(const std::string& name) {
    throw std::invalid_argument("Unregistered native pair cost: " + name);
}
// Resolve a ternary cost by name. No default functions are installed.
inline Triple TripleCost(const std::string& name) {
    throw std::invalid_argument("Unregistered native ternary cost: " + name);
}
} // namespace gems_native
