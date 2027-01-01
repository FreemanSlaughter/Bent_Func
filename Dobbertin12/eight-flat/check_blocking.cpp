// g++ -O3 -std=c++17 -march=native check_blocking.cpp -o check_blocking
// Exhaustive check for the nonplateaued eight-flat obstruction, Section 3.
// Standard output gives n h candidate_count survivor_count least_critical_count.
// A least_critical_count of 999 denotes an empty survivor list.
#include <algorithm>
#include <cstdlib>
#include <iostream>

using std::max;
using std::min;

int main() {
    for (int h = 4; h <= 8; ++h) {
        for (int n = max(h + 1, 7); n <= 13; ++n) {
            const int k = n - h;
            const int d = min(k, h), m = max(k, h);
            int rows[13] = {};
            long long survivors = 0, candidates = 0;
            int minimum = 999;

            // Enumerate A or its transpose with d columns. The row integers
            // are nondecreasing. Within adjacent columns still tied on all
            // previous rows, a one goes to the lower bit before a zero.
            const auto generate = [&](auto&& recurse, int i, int ties) -> void {
                if (i < m) {
                    const int first = i == 0 ? 0 : rows[i-1];
                    for (int v = first; v < (1 << d); ++v) {
                        if ((v >> 1) & ~v & ties) continue;
                        rows[i] = v;
                        recurse(recurse, i + 1, ties & ~(v ^ (v >> 1)));
                    }
                    return;
                }

                int points[13] = {};
                for (int j = 0; j < h; ++j) points[j] = 1 << j;
                if (h >= k) {
                    for (int u = 0; u < h; ++u)
                        for (int j = 0; j < k; ++j)
                            if ((rows[u] >> j) & 1) points[h+j] |= 1 << u;
                } else {
                    for (int j = 0; j < k; ++j) points[h+j] = rows[j];
                }
                for (int j = h; j < n; ++j) {
                    if (__builtin_popcount(points[j]) < 2) return;
                    for (int t = h; t < j; ++t)
                        if (points[t] == points[j]) return;
                }
                ++candidates;

                // A linear form whose kernel contains fewer than three
                // points cannot obstruct all pairs of linear forms.
                const int all = (1 << h) - 1;
                int mask[256] = {};
                for (int x = all; x >= 1; --x) {
                    int zeros = x ^ all;
                    for (int j = h; j < n; ++j)
                        if (!__builtin_parity(points[j] & x)) zeros |= 1 << j;
                    if (__builtin_popcount(zeros) < 3) return;
                    mask[x] = zeros;
                }

                // Discard the case where the origin and seven points form
                // a linear 3-space. This case has a separate analytic proof.
                bool member[256] = {};
                for (int j = 0; j < n; ++j) member[points[j]] = true;
                for (int j = 0; j < n; ++j)
                    for (int t = 0; t < j; ++t)
                        if (member[points[j] ^ points[t]])
                            for (int u = 0; u < t; ++u)
                                if (member[points[j] ^ points[u]] &&
                                    member[points[t] ^ points[u]] &&
                                    member[points[j] ^ points[t] ^ points[u]])
                                    return;

                // Each independent pair defines a codimension-two section.
                int critical = 0;
                for (int x = all; x > 1; --x) {
                    for (int y = x - 1; y >= 1; --y) {
                        int intersection = mask[x] & mask[y];
                        if (!intersection) return;
                        if (!(intersection & (intersection - 1)))
                            critical |= intersection;
                    }
                }
                ++survivors;
                minimum = min(minimum, __builtin_popcount(critical));
                if (n < 10 || minimum < 10 || h > n - 6) {
                    std::cerr << "Failed for n=" << n << " h=" << h << '\n';
                    std::exit(1);
                }
            };
            generate(generate, 0, (1 << (d-1)) - 1);
            std::cout << n << ' ' << h << ' ' << candidates << ' '
                      << survivors << ' ' << minimum << std::endl;
        }
    }
}
