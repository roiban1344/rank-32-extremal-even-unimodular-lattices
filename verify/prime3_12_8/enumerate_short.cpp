// Exact Fincke–Pohst traversal of the fraction-free LDL data produced by
// verify_prime3_pilot.integer_ldlt, one vector from each opposite pair.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Wide = __int128_t;
using Integer = int64_t;

Wide add(Wide a, Wide b) {
    Wide result;
    if (__builtin_add_overflow(a, b, &result)) throw std::overflow_error("addition");
    return result;
}

Wide subtract(Wide a, Wide b) {
    Wide result;
    if (__builtin_sub_overflow(a, b, &result)) throw std::overflow_error("subtraction");
    return result;
}

Wide multiply(Wide a, Wide b) {
    Wide result;
    if (__builtin_mul_overflow(a, b, &result)) throw std::overflow_error("multiplication");
    return result;
}

Wide floor_divide(Wide a, Integer b) {
    return a / b - (a % b < 0);
}

Wide integer_sqrt(Wide value) {
    if (value < 0) throw std::runtime_error("negative node budget");
    if (!value) return 0;
    Wide root = static_cast<Wide>(std::sqrt(static_cast<long double>(value)));
    while (root > value / root) --root;
    while (root + 1 <= value / (root + 1)) ++root;
    return root;
}

struct Enumeration {
    std::vector<Integer> minors;
    std::vector<std::vector<Integer>> upper;
    std::vector<Integer> point;

    void visit(int i, Wide budget, bool nonzero) {
        if (i < 0) {
            if (nonzero) {
                for (size_t j = 0; j < point.size(); ++j) std::cout << (j ? " " : "") << point[j];
                std::cout << '\n';
            }
            return;
        }
        Wide offset = 0;
        for (size_t j = i + 1; j < point.size(); ++j) offset = add(offset, multiply(upper[i][j], point[j]));
        const auto pivot = minors[i + 1];
        const auto scaled = multiply(budget, minors[i]);
        const auto radius = integer_sqrt(scaled);
        auto lo = subtract(0, floor_divide(add(radius, offset), pivot));
        if (!nonzero) lo = std::max<Wide>(0, lo);
        const auto hi = floor_divide(subtract(radius, offset), pivot);
        if (lo < std::numeric_limits<Integer>::min() || hi > std::numeric_limits<Integer>::max()) {
            throw std::overflow_error("enumerated coordinate");
        }
        for (Wide coordinate = lo; coordinate <= hi; ++coordinate) {
            point[i] = static_cast<Integer>(coordinate);
            const auto center = add(offset, multiply(pivot, coordinate));
            const auto rest = subtract(scaled, multiply(center, center));
            if (rest < 0 || rest % pivot) throw std::runtime_error("invalid remaining budget");
            visit(i - 1, rest / pivot, nonzero || coordinate != 0);
        }
    }
};

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        int n, bound;
        if (!(std::cin >> n >> bound) || n < 1 || n > 32 || bound < 0) return 1;
        Enumeration e;
        e.minors.resize(n + 1);
        e.upper.assign(n, std::vector<Integer>(n));
        e.point.resize(n);
        for (auto& d : e.minors) if (!(std::cin >> d) || d <= 0) return 1;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) if (!(std::cin >> e.upper[i][j])) return 1;
        }
        e.visit(n - 1, multiply(e.minors.back(), bound), false);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
