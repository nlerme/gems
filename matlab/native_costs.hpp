// SPDX-License-Identifier: MIT
#pragma once
#include <string>
#include <stdexcept>
namespace gems_native {
// Compiled callback registry. Arguments use the zero-based C++ convention.
using Unary = double (*)(int, int);
using Pair = double (*)(int, int, int);
using Triple = double (*)(int, int, int, int);
inline double zero(int, int) {
    return 0;
}
inline double tv(int, int a, int b) {
    return std::abs(a - b);
}
inline double potts(int, int a, int b) {
    return a != b;
}
inline double disagreement(int, int a, int b, int c) {
    return a != b || b != c;
}
inline Unary unary(const std::string& name) {
    if (name == "zero")
        return &zero;
    throw std::invalid_argument("Unknown native unary");
}
inline Pair pair(const std::string& name) {
    if (name == "tv")
        return &tv;
    if (name == "potts")
        return &potts;
    throw std::invalid_argument("Unknown native pair");
}
inline Triple triple(const std::string& name) {
    if (name == "disagreement")
        return &disagreement;
    throw std::invalid_argument("Unknown native triple");
}
} // namespace gems_native
