// Enumerate a short-line set under orthogonal reflections, then take the
// unitary orbits of the resulting finite set. Line indices are zero-based.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <vector>

using Line = uint16_t;
using Permutation = std::vector<Line>;

struct PointHash {
    template<size_t width>
    size_t operator()(const std::array<Line, width>& lines) const {
        uint64_t hash = 14695981039346656037ULL;
        for (Line line : lines) hash = (hash ^ line) * 1099511628211ULL;
        return hash;
    }
};

std::vector<Permutation> read_permutations(size_t count, size_t line_count) {
    std::vector<Permutation> actions(count, Permutation(line_count));
    for (auto& action : actions) {
        std::vector<bool> used(line_count);
        for (auto& image : action) {
            if (!(std::cin >> image) || image >= line_count || used[image]) {
                throw std::runtime_error("invalid permutation of the lines");
            }
            used[image] = true;
        }
    }
    return actions;
}

template<size_t width>
std::array<Line, width> act_on_set(const Permutation& action, const std::array<Line, width>& lines) {
    std::array<Line, width> image;
    for (size_t i = 0; i < lines.size(); ++i) image[i] = action[lines[i]];
    std::sort(image.begin(), image.end());
    return image;
}

template<size_t width>
int first_forbidden(const std::array<Line, width>& lines, const std::vector<bool>& forbidden) {
    auto match = std::find_if(lines.begin(), lines.end(), [&](Line line) { return forbidden[line]; });
    return match == lines.end() ? -1 : int(*match);
}

template<size_t width>
int count_orbits() {
    using Point = std::array<Line, width>;
    struct OrbitPoint {
        Point lines;
        uint32_t parent;
        uint16_t generator;
    };
    try {
        size_t lines, reflection_count, unitary_count, forbidden_count, expected_orbit;
        if (!(std::cin >> lines >> reflection_count >> unitary_count >> forbidden_count >> expected_orbit)
            || lines != 3280 || reflection_count == 0 || reflection_count > 65535
            || expected_orbit == 0 || expected_orbit > UINT32_MAX) {
            throw std::runtime_error("invalid orbit input dimensions");
        }
        Point seed;
        for (auto& line : seed) {
            if (!(std::cin >> line) || line >= lines) throw std::runtime_error("invalid seed line");
        }
        std::sort(seed.begin(), seed.end());
        if (std::adjacent_find(seed.begin(), seed.end()) != seed.end()) throw std::runtime_error("repeated seed line");
        std::vector<bool> forbidden(lines);
        for (size_t i = 0; i < forbidden_count; ++i) {
            size_t line;
            if (!(std::cin >> line) || line >= lines || forbidden[line]) throw std::runtime_error("invalid forbidden line");
            forbidden[line] = true;
        }
        auto reflections = read_permutations(reflection_count, lines);
        auto unitary = read_permutations(unitary_count, lines);

        std::unordered_map<Point, uint32_t, PointHash> index;
        std::vector<OrbitPoint> orbit;
        index.reserve(expected_orbit);
        orbit.reserve(expected_orbit);
        index.emplace(seed, 0);
        orbit.push_back({seed, 0, 0});
        for (uint32_t i = 0; i < orbit.size(); ++i) {
            for (uint16_t j = 0; j < reflections.size(); ++j) {
                auto candidate = act_on_set(reflections[j], orbit[i].lines);
                if (index.emplace(candidate, orbit.size()).second) {
                    if (orbit.size() == expected_orbit) throw std::runtime_error("orbit exceeds the bound");
                    orbit.push_back({candidate, i, j});
                }
            }
        }
        if (orbit.size() != expected_orbit) throw std::runtime_error("orbit does not reach the bound");
        if (unitary.empty()) {
            std::cout << "{\"orbit_size\":" << orbit.size() << "}\n";
            return 0;
        }

        std::vector<bool> seen(orbit.size());
        std::cout << "{\"orbit_size\":" << orbit.size() << ",\"double_cosets\":[\n";
        bool first = true;
        for (uint32_t i = 0; i < orbit.size(); ++i) {
            if (seen[i]) continue;
            const int forbidden_line = first_forbidden(orbit[i].lines, forbidden);
            std::vector<uint32_t> members{ i };
            seen[i] = true;
            for (size_t j = 0; j < members.size(); ++j) {
                const auto& current = orbit[members[j]].lines;
                if ((first_forbidden(current, forbidden) < 0) != (forbidden_line < 0)) {
                    throw std::runtime_error("unitary action changes the extremality predicate");
                }
                for (auto& u : unitary) {
                    auto target = index.find(act_on_set(u, current));
                    if (target == index.end()) throw std::runtime_error("unitary image outside orthogonal orbit");
                    if (seen[target->second]) continue;
                    seen[target->second] = true;
                    members.push_back(target->second);
                }
            }
            std::vector<uint16_t> word;
            for (uint32_t p = i; p != 0; p = orbit[p].parent) word.push_back(orbit[p].generator);
            if (!first) std::cout << ",\n";
            first = false;
            std::cout << "{\"size\":" << members.size() << ",\"forbidden_line\":" << forbidden_line << ",\"word\":[";
            for (auto it = word.rbegin(); it != word.rend(); ++it) {
                if (it != word.rbegin()) std::cout << ',';
                std::cout << *it;
            }
            std::cout << "]}";
        }
        std::cout << "]}\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

int main(int argc, char** argv) {
    if (argc == 1) return count_orbits<18>();
    if (argc == 2 && std::string_view(argv[1]) == "--e8") return count_orbits<120>();
    std::cerr << "usage: prime3-line-counter [--e8]\n";
    return 1;
}
