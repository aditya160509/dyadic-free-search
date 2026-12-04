#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <numeric>
#include <vector>

using Mask = uint64_t;
constexpr std::array<int, 4> low{0, 1, 3, 5}, high{0, 2, 6, 14};

bool hits(int a, int b) {
    int power = 4;
    while (power < a) power *= 2;
    return power <= b;
}

struct Collar {
    int vertices;
    std::vector<std::array<int, 2>> edges;
    std::vector<Mask> cycles;
    explicit Collar(const std::vector<int>& lengths) : vertices(2 * lengths.size()) {
        int n = lengths.size();
        std::vector<Mask> faces(n + 1);
        auto add = [&](int a, int b) {
            Mask bit = Mask{1} << edges.size();
            edges.push_back({a, b});
            return bit;
        };
        std::vector<Mask> inner(n), spokes(n);
        for (int i = 0; i < n; ++i) {
            inner[i] = add(i, (i + 1) % n);
            spokes[i] = add(i, n + i);
            faces[0] |= inner[i];
        }
        for (int i = 0; i < n; ++i) {
            int j = (i + 1) % n;
            faces[i + 1] = inner[i] | spokes[i] | spokes[j];
            int a = n + i;
            for (int k = 0; k < lengths[i] - 4; ++k) {
                faces[i + 1] |= add(a, vertices);
                a = vertices++;
            }
            faces[i + 1] |= add(a, n + j);
        }
        assert(vertices < 64 && edges.size() < 64);
        for (int selection = 1; selection < (1 << (n + 1)); ++selection) {
            Mask subset = 0, present = 0;
            for (int j = 0; j <= n; ++j) if (selection >> j & 1) subset ^= faces[j];
            std::vector<std::vector<int>> adj(vertices);
            for (size_t j = 0; j < edges.size(); ++j) if (subset >> j & 1) {
                auto [a, b] = edges[j];
                adj[a].push_back(b); adj[b].push_back(a);
                present |= (Mask{1} << a) | (Mask{1} << b);
            }
            if (!present || std::any_of(adj.begin(), adj.end(), [](const auto& v) {
                return !v.empty() && v.size() != 2;
            })) continue;
            Mask reached = 0;
            int start = __builtin_ctzll(present), at = start, prev = -1;
            do {
                reached |= Mask{1} << at;
                int next = adj[at][0] == prev ? adj[at][1] : adj[at][0];
                prev = at;
                at = next;
            } while (at != start);
            if (reached == present) cycles.push_back(present);
        }
    }
    void check_cycles() const {
        std::vector<std::vector<int>> adj(vertices);
        for (auto [a, b] : edges) { adj[a].push_back(b); adj[b].push_back(a); }
        std::vector<Mask> found;
        for (int start = 0; start < vertices; ++start) {
            auto dfs = [&](auto&& self, int v, int first, Mask seen) -> void {
                for (int w : adj[v]) {
                    if (w == start && v > first && __builtin_popcountll(seen) >= 3) found.push_back(seen);
                    if (w <= start || (seen >> w & 1)) continue;
                    self(self, w, first < 0 ? w : first, seen | (Mask{1} << w));
                }
            };
            dfs(dfs, start, -1, Mask{1} << start);
        }
        auto expected = cycles;
        std::sort(found.begin(), found.end()); std::sort(expected.begin(), expected.end());
        assert(found == expected);
    }
};

struct Search {
    struct State { int size, lo, hi, unknown; };
    std::vector<State> states;
    std::vector<std::vector<int>> incident, best_high;
    std::vector<int> colors;
    long long nodes = 0, limit;
    bool prohibit_plain;
    Search(const Collar& collar, long long max_nodes, bool nonplain)
        : incident(collar.vertices), best_high(collar.vertices + 1), colors(collar.vertices, -1),
          limit(max_nodes), prohibit_plain(nonplain) {
        for (Mask mask : collar.cycles) {
            int size = __builtin_popcountll(mask);
            for (; mask; mask &= mask - 1) incident[__builtin_ctzll(mask)].push_back(states.size());
            states.push_back({size, 0, 0, size});
        }
        best_high[0] = {0};
        for (int r = 1; r <= collar.vertices; ++r) {
            best_high[r].assign(5 * r + 1, 1000000);
            for (size_t a = 0; a < best_high[r - 1].size(); ++a)
                for (int c = 0; c < 4; ++c)
                    best_high[r][a + low[c]] = std::min(best_high[r][a + low[c]], best_high[r - 1][a] + high[c]);
        }
    }
    void put(int v, int c, int sign) {
        colors[v] = sign == 1 ? c : -1;
        for (int j : incident[v]) {
            states[j].lo += sign * low[c]; states[j].hi += sign * high[c]; states[j].unknown -= sign;
        }
    }
    bool feasible(const State& s, int c) const {
        const auto& best = best_high[s.unknown - 1];
        int a = s.size + s.lo + low[c], b = s.size + s.hi + high[c];
        for (size_t d = 0; d < best.size(); ++d)
            if (best[d] < 1000000 && !hits(a + d, b + best[d])) return true;
        return false;
    }
    int solve(int remaining, bool has_color) {
        if (++nodes > limit) return -1;
        if (!remaining) {
            if (prohibit_plain && !has_color) return 0;
            for (auto s : states) if (hits(s.size + s.lo, s.size + s.hi)) return 0;
            return 1;
        }
        int pick = -1;
        std::vector<int> domain;
        for (size_t v = 0; v < colors.size(); ++v) if (colors[v] < 0) {
            std::vector<int> options;
            for (int c = 0; c < 4; ++c) {
                bool ok = true;
                for (int j : incident[v]) if (!feasible(states[j], c)) { ok = false; break; }
                if (ok) options.push_back(c);
            }
            if (options.empty()) return 0;
            if (pick < 0 || options.size() < domain.size() ||
                (options.size() == domain.size() && incident[v].size() > incident[pick].size())) {
                pick = v; domain = std::move(options);
            }
        }
        for (int c : domain) {
            put(pick, c, 1);
            int answer = solve(remaining - 1, has_color || c != 0);
            if (answer) return answer;
            put(pick, c, -1);
        }
        return 0;
    }
};

void check_assignments(const Collar& collar) {
    constexpr int free = 6;
    for (int seed = 0; seed < 8; ++seed) {
        Search search(collar, 1000000, false);
        std::vector<int> color(collar.vertices);
        bool has_color = false;
        for (int i = free; i < collar.vertices; ++i) {
            color[i] = seed < 4 ? (i + seed) % 4 : 0;
            search.put(i, color[i], 1);
            has_color |= color[i] != 0;
        }
        bool survivor = false;
        for (int row = 0; row < (1 << (2 * free)); ++row) {
            for (int i = 0; i < free; ++i) color[i] = (row >> (2 * i)) & 3;
            bool any = false;
            for (Mask mask : collar.cycles) {
                int a = __builtin_popcountll(mask), b = a;
                for (; mask; mask &= mask - 1) {
                    int c = color[__builtin_ctzll(mask)]; a += low[c]; b += high[c];
                }
                if (hits(a, b)) { any = true; break; }
            }
            survivor |= !any;
        }
        assert(search.solve(free, has_color) == int(survivor));
    }
}

void check_fans(int first, int last) {
    Collar collar(std::vector<int>(5, 6));
    collar.check_cycles();
    std::vector<int> bases;
    for (Mask cycle : collar.cycles)
        if ((cycle >> 10 & 3) == 3 && (cycle >> 12 & 3) == 0)
            bases.push_back(__builtin_popcountll(cycle));
    std::sort(bases.begin(), bases.end());
    bases.erase(std::unique(bases.begin(), bases.end()), bases.end());
    assert((bases == std::vector<int>{6,9,10,11,13,14,15,18}));
    std::vector<std::vector<std::array<int,2>>> sums(last - 2);
    sums[0].push_back({0,0});
    for (int i = 1; i <= last - 3; ++i) {
        for (auto [a,b] : sums[i-1]) for (int c=0;c<4;++c)
            sums[i].push_back({a+low[c], b+high[c]});
        std::sort(sums[i].begin(), sums[i].end());
        sums[i].erase(std::unique(sums[i].begin(), sums[i].end()), sums[i].end());
    }
    for (int d=first; d<=last; ++d) for (int e=d; e<=last; ++e) {
        int tested=0, survives=0;
        for (int c=0; c<4; ++c) for (auto [a,b] : sums[d-3]) for (auto [x,y] : sums[e-3]) {
            ++tested;
            bool found=false;
            for (int base : bases) {
                found |= hits(base+d-2+low[c]+a, base+d-2+high[c]+b);
                found |= hits(base+e-2+low[c]+x, base+e-2+high[c]+y);
                found |= hits(base+d+e-6+low[c]+a+x, base+d+e-6+high[c]+b+y);
            }
            if (!found) ++survives;
        }
        std::cout << "fan " << d << ' ' << e << " : " << survives << " / " << tested << " survive\n";
    }
}

int main(int argc, char** argv) {
    if (argc != 5) return 2;
    int n = std::atoi(argv[1]), first = std::atoi(argv[2]), last = std::atoi(argv[3]);
    long long limit = std::atoll(argv[4]);
    if (n < 4 || n > 5 || first < 5 || last > 10 || first > last || limit < 1) return 2;
    if (std::getenv("FAN")) { check_fans(first,last); return 0; }
    std::vector<int> d(n, first);
    int all = 0, only_plain = 0, survivors = 0, unknown = 0;
    do {
        bool canonical = true;
        for (int shift = 0; shift < n; ++shift) for (int step : {-1, 1}) {
            std::vector<int> other(n);
            for (int i = 0; i < n; ++i) other[i] = d[(shift + step * i + n) % n];
            if (other < d) canonical = false;
        }
        static long long idx_ = -1;
        if (canonical) { ++idx_; const char* sh = std::getenv("SHARD"); const char* ns = std::getenv("NSHARD");
            if (sh && ns && idx_ % std::atoi(ns) != std::atoi(sh)) canonical = false; }
        if (canonical) {
            Collar collar(d);
            if (std::getenv("CHECK")) { collar.check_cycles(); check_assignments(collar); }
            bool plain_avoids = std::none_of(collar.cycles.begin(), collar.cycles.end(), [](Mask m) {
                int size = __builtin_popcountll(m);
                return hits(size, size);
            });
            Search search(collar, limit, plain_avoids);
            int result = search.solve(collar.vertices, false);
            if (result < 0) ++unknown;
            else if (result) ++survivors;
            else if (plain_avoids) ++only_plain;
            else ++all;
            for (int x : d) std::cout << x << ' ';
            std::cout << " : " << (result < 0 ? "OPEN" : result ? "SURVIVOR" : plain_avoids ? "ONLY_PLAIN" : "ALL_HIT")
                      << " nodes=" << search.nodes;
            if (result == 1) {
                std::cout << " colors=";
                for (int x : search.colors) std::cout << x;
            }
            std::cout << std::endl;
        }
        int i = n - 1;
        for (; i >= 0 && d[i] == last; --i) d[i] = first;
        if (i < 0) break;
        ++d[i];
    } while (true);
    std::cout << "summary all=" << all << " only_plain=" << only_plain
              << " survivors=" << survivors << " open=" << unknown << '\n';
}
