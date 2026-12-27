// SPDX-License-Identifier: MIT
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <stdexcept>
#include <vector>

namespace gems {
// Column-major lattice. Singleton axes contribute no offsets or stride changes.
class GridShape {
    std::vector<int> size_, stride_;
    int n_ = 1;
    int level_;

    static int gcd(int a, int b) {
        while (b) {
            int r = a % b;
            a = b;
            b = r;
        }
        return a;
    }

    // Visit one orientation of each primitive direction. A false result stops the scan.
    template <class F>
    bool directions(int axis, int delta, int divisor, std::vector<int>& offset, F& visit) const {
        if (axis < 0)
            return divisor != 1 || visit(offset, delta);
        int radius = std::min(level_, size_[axis] - 1);
        for (int x = delta ? -radius : 0; x <= radius; ++x) {
            offset[axis] = x;
            if (!directions(axis - 1, delta + x * stride_[axis], gcd(divisor, std::abs(x)), offset,
                            visit))
                return false;
        }
        return true;
    }

    // Traverse the overlap of the grid and its translation, one contiguous row at a time.
    template <class F>
    void rows(int axis, int base, int delta, const std::vector<int>& offset, F& write) const {
        int begin = std::max(0, -offset[axis]);
        int end = size_[axis] - std::max(0, offset[axis]);
        if (axis == 0) {
            for (int i = begin; i < end; ++i)
                write(base + i, base + i + delta);
            return;
        }
        for (int i = begin; i < end; ++i)
            rows(axis - 1, base + i * stride_[axis], delta, offset, write);
    }

  public:
    GridShape(const std::vector<int>& shape, int connectivity) : level_(connectivity) {
        if (shape.size() < 2 || level_ < 0)
            throw std::invalid_argument("Expected at least two axes and nonnegative connectivity");
        for (int s : shape) {
            if (s < 1 || s > (INT32_MAX - 1) / n_)
                throw std::invalid_argument("Invalid grid dimensions or too many sites");
            if (s > 1) {
                size_.push_back(s);
                stride_.push_back(n_);
                n_ *= s;
            }
        }
    }
    int sites() const { return n_; }

    template <class F> void for_each_direction(F visit) const {
        std::vector<int> offset(size_.size());
        if (level_ > 0) {
            directions(int(size_.size()) - 1, 0, 0, offset, visit);
            return;
        }
        for (std::size_t i = 0; i < size_.size(); ++i) {
            offset[i] = 1;
            if (!visit(offset, stride_[i]))
                return;
            offset[i] = 0;
        }
    }

    int pair_count() const {
        int total = 0;
        for_each_direction([&](const std::vector<int>& offset, int) {
            int count = 1;
            for (std::size_t i = 0; i < offset.size(); ++i)
                count *= size_[i] - std::abs(offset[i]);
            if (count >= INT32_MAX - total)
                throw std::length_error("Too many grid pairs for 32-bit indices");
            total += count;
            return true;
        });
        return total;
    }

    template <class F> void for_each_pair(F write) const {
        for_each_direction([&](const std::vector<int>& offset, int delta) {
            rows(int(size_.size()) - 1, 0, delta, offset, write);
            return true;
        });
    }
};
} // namespace gems
