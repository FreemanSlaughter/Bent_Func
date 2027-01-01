// Finite step in finish.md. Each alternating matrix on five coordinates
// is encoded by its ten strict lower-triangle entries, in row order.
#include <cassert>
#include <iostream>

int main() {
    int coordinate[5][5] = {}, top[32] = {}, rank[1024] = {};
    int n = 0;
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < i; ++j)
            coordinate[i][j] = coordinate[j][i] = 1 << n++;
    for (int x = 0; x < 32; ++x)
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < i; ++j)
                if ((x >> i & 1) && (x >> j & 1))
                    top[x] |= coordinate[i][j];

    // An alternating 5 by 5 matrix has rank four exactly when at
    // least one of the five principal Pfaffians of order four is 1.
    for (int mask = 1; mask < 1024; ++mask) {
        rank[mask] = 2;
        auto entry = [&](int i, int j) { return (mask & coordinate[i][j]) != 0; };
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < i; ++j)
                for (int k = 0; k < j; ++k)
                    for (int l = 0; l < k; ++l)
                        if ((entry(i,j) && entry(k,l)) ^
                            (entry(i,k) && entry(j,l)) ^
                            (entry(i,l) && entry(j,k)))
                            rank[mask] = 4;
    }
    int kept = 0;
    for (int M = 0; M < 1024; ++M) {
        for (int N = 0; N < 1024; ++N) {
            int z = 0, v = 0;
            for (int b = 0; b < 32; ++b) {
                int A = top[b] ^ ((b & 8) ? M : 0) ^ ((b & 16) ? N : 0);
                z += rank[A] == 0;
                v += rank[A] == 4;
            }
            if (v <= 2*z) {
                assert(z == 6 && v == 6);
                ++kept;
            }
        }
    }
    assert(kept == 192);
    std::cout << "Pencils verified. 192 retained." << std::endl;
}
