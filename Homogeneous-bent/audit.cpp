// Fresh checks in the original coordinates for the 22- and 48-bit quintics.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -O3 -std=c++17 audit.cpp -o audit
// ./audit v24.txt
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

using Word = std::uint32_t;

static void check(bool ok) {
    if (!ok) throw std::runtime_error("Independent certificate check failed");
}

// Boolean subset transform for packed output bits.
static void zeta(std::vector<Word>& table) {
    for (Word w = 1; w < table.size(); w *= 2)
        for (Word y = 0; y < table.size(); y += w*2)
            for (Word i = y; i < y+w; i++)
                table[i+w] ^= table[i];
}

static void audit48(const char* file) {
    // Trial division by every possible odd divisor of degree at most 12.
    constexpr Word P = 0x100001b;
    for (Word d = 3; d < (1u<<13); d += 2) {
        Word a = P;
        while (a && __builtin_clz(a) <= __builtin_clz(d))
            a ^= d << (__builtin_clz(d) - __builtin_clz(a));
        check(a != 0);
    }

    // Build h(y) simultaneously for all 24 outputs and all 2^24 choices of y.
    std::vector<Word> h(1u<<24);
    std::ifstream words(file);
    for (Word x = 0; x < h.size(); x++) {
        if (__builtin_popcount(x) != 5) continue;
        check(bool(words >> std::hex >> h[x]));
        check(h[x] < (1u<<24));
    }
    words >> std::ws;
    check(words.eof());
    zeta(h);

    Word Z[24] = {};
    for (Word i = 0; i < 24; i++)
        for (Word p : {1,3,4,6,7,11,12,14,15,17,18,23})
            Z[i] |= 1u << ((p+i)%24);

    // Enumerate supports of size at most four in the original (x,b) inputs.
    // The formula has degree at most five. Vanishing here is equivalent
    // to every coefficient below degree five being zero.
    Word total = 0;
    auto test = [&](auto&& self, Word pos, Word depth, Word y, Word b) -> void {
        Word val = h[y], product = b;
        for (Word j = 0; j < 24; j++) {
            val ^= Word(__builtin_parity(y & product)) << j;
            product <<= 1;
            if (product >> 24) product ^= P;
        }
        check(val == 0);
        total++;
        if (depth == 4) return;
        for (Word i = pos; i < 48; i++) {
            if (i < 24) self(self, i+1, depth+1, y^(1u<<i), b);
            else self(self, i+1, depth+1, y^Z[i-24], b^(1u<<(i-24)));
        }
    };
    test(test,0,0,0,0);
    check(total == 213053);
    std::cout << "48 inputs, all 24 outputs vanish at " << total
              << " points of weight below five. The field polynomial is irreducible.\n";
}

static void audit22() {
    // W[i] is the support of the i-th linear form of y in (x,b).
    Word W[11] = {}, M[11] = {}, Z[11] = {};
    for (Word j = 0; j < 11; j++) {
        for (Word k : {0,1,2,4,5,7}) {
            Word i = (j+k)%11;
            W[i] |= 1u << (11+j);
            Z[j] |= 1u << i;
        }
        W[j] |= 1u << j;
        M[j] = 2047 ^ Z[j];
    }
    std::vector<Word> anf(1u<<22);

    // Expand the pairing y^T M b, reducing squares with a bitwise union.
    for (Word i = 0; i < 11; i++)
        for (Word j = 0; j < 11; j++)
            if ((M[j] >> i) & 1u)
                for (Word b = W[i]; b; b &= b-1)
                    anf[(b & -b) | (1u<<(j+11))] ^= 1;

    // Expand the five chosen forms directly in the Boolean ring.
    for (Word x = 0; x < 2048; x++) {
        if (__builtin_popcount(x) != 5) continue;
        bool keep = true;
        for (Word j = 0; j < 11; j++)
            keep ^= (x & Z[j]) == x || (x & M[j]) == x;
        if (!keep) continue;
        auto expand = [&](auto&& self, Word r, Word out) -> void {
            if (!r) {
                anf[out] ^= 1;
                return;
            }
            Word i = __builtin_ctz(r);
            for (Word b = W[i]; b; b &= b-1)
                self(self, r^(1u<<i), out|(b & -b));
        };
        expand(expand,x,0);
    }
    int terms = 0;
    for (Word x = 0; x < anf.size(); x++) {
        if (!anf[x]) continue;
        check(__builtin_popcount(x) == 5);
        terms++;
    }
    check(terms == 22176);

    // Evaluate this expanded ANF and perform the full Walsh transform.
    zeta(anf);
    std::vector<int> walsh(anf.size());
    for (Word i = 0; i < anf.size(); i++) walsh[i] = 1 - 2*int(anf[i]);
    for (Word w = 1; w < walsh.size(); w *= 2)
        for (Word y = 0; y < walsh.size(); y += w*2)
            for (Word i = y; i < y+w; i++) {
                int t = walsh[i], r = walsh[i+w];
                walsh[i+w] = t-r;
                walsh[i] = t+r;
            }
    std::map<int,int> hist;
    for (int x : walsh) hist[x]++;
    check(hist.size() == 2 && hist[2048] == 2098176 && hist[-2048] == 2096128);
    std::cout << "22 inputs, " << terms << " quintics only. Walsh +2048 at "
              << hist[2048] << " frequencies and -2048 at " << hist[-2048] << ".\n";
}

int main(int argc, char** argv) {
    audit22();
    audit48(argc > 1 ? argv[1] : "v24.txt");
}
