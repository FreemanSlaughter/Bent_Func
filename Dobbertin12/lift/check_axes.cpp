// Compile with g++ -std=c++17 -O2 check_axes.cpp -o check_axes
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
int main() {
    int wedge[16] = {}, minimum[64] = {};
    for (int x = 0; x < 16; ++x) {
        int bit = 0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < i; ++j, ++bit)
                if ((x >> i & 1) && (x >> j & 1)) wedge[x] |= 1 << bit;
    }
    for (int z = 1; z < 64; ++z) {
        int pf = ((z & 1) && (z & 32)) ^ ((z & 2) && (z & 16)) ^ ((z & 4) && (z & 8));
        minimum[z] = 4 + 2 * pf;
    }
    int checked = 0, none = 0, three = 0;
    for (int a = 1; a < 64; ++a) for (int b = a+1; b < 64; ++b) {
        if (b >= (a^b)) continue;
        std::vector<int> representatives;
        int column[64] = {};
        for (int x = 0; x < 64; ++x) {
            if (x == std::min({x, x^a, x^b, x^a^b})) representatives.push_back(x);
            for (int d : {0, a, b, a^b}) column[x] += minimum[x^d];
        }
        for (int i : representatives) for (int j : representatives) for (int k : representatives) {
            ++checked;
            auto matrix = [&](int x) { return wedge[x] ^ ((x&1)?i:0) ^ ((x&2)?j:0) ^ ((x&4)?k:0); };
            int h = 0;
            for (int x = 0; x < 16; ++x) h += column[matrix(x)];
            if (h > 258) continue;
            assert(h == 252);
            int eligible = 0, total = 0;
            for (int q = 1; q < 8; ++q) {
                bool ok = true;
                for (int d : {0, a, b, a^b}) {
                    int z = matrix(q)^d;
                    int v = ((z&1)<<2) | (z&2) | ((z&4)>>2);
                    if (!v || __builtin_parity(v&q)) ok = false;
                }
                if (ok) { ++eligible; total ^= q; }
            }
            assert(total == 0 && (eligible == 0 || eligible == 3));
            if (eligible) ++three; else ++none;
        }
    }
    std::cout << checked << " cases, " << none << " with none, " << three << " with three.\n";
    assert(checked == 651*4096 && none == 1008 && three == 168);
}
