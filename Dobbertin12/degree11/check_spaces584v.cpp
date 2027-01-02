// Independent exhaustive scan for vary584v.md.
//
//   python3 check_vary584v.py --dump | ./check_spaces584v
//
// Input: twelve lines "b j F(0) ... F(1023)", F the unnormalized transform of the
// indicator of a ten-bit core of weight b<=280. For d=4 and d=6 the program lists
// every linear d-space R of slopes (all 53743987 of them, by reduced bases), keeps
// those with sum of |F| over nonzero points at least N=b+2^(d/2)(b+m-584),
// m=512-2^(9-d/2), and then tries every quadratic sign S on R with S(0)=1.
// It counts the spaces kept, the signs with sum F S = -N, and the bent ones among
// them. No projection, pruning, or symmetry is used. The counts must agree with
// the pruned search in check_vary584v.py.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <map>

static const int M = 12;
static int16_t AF[1024][16];  // |F| per model, F(0) replaced by zero
static int F[M][1024];
static int weightOf[M], modelOf[M];
static long long kept[M][2], signsHit[M][2], bentHit[M][2];
static long long leaves[2];
static int D;               // current dimension, 4 or 6
static int target[M];
static int elems[64];
static uint64_t gsign[1 << 15];  // quadratic sign tables on six bits
static bool gbent[1 << 15];
static uint16_t qsign4[64];
static bool qbent4[64];

static int rank_alt(const std::vector<std::vector<int>>& a) {
    int n = a.size(), r = 0;
    std::vector<uint32_t> rows(n);
    for (int i = 0; i < n; i++) {
        uint32_t v = 0;
        for (int j = 0; j < n; j++) v |= (uint32_t)(a[i][j] & 1) << j;
        rows[i] = v;
    }
    for (int c = 0; c < n; c++) {
        int p = -1;
        for (int i = r; i < n; i++) if (rows[i] >> c & 1) { p = i; break; }
        if (p < 0) continue;
        std::swap(rows[r], rows[p]);
        for (int i = 0; i < n; i++) if (i != r && (rows[i] >> c & 1)) rows[i] ^= rows[r];
        r++;
    }
    return r;
}

static void tables() {
    // d=6: index c runs over the 15 pair coefficients.
    for (int c = 0; c < (1 << 15); c++) {
        std::vector<std::vector<int>> a(6, std::vector<int>(6, 0));
        int k = 0;
        for (int i = 0; i < 6; i++) for (int j = i + 1; j < 6; j++, k++) a[i][j] = a[j][i] = c >> k & 1;
        uint64_t s = 0;
        for (int u = 0; u < 64; u++) {
            int v = 0;
            for (int i = 0; i < 6; i++) for (int j = i + 1; j < 6; j++) v ^= a[i][j] & (u >> i) & (u >> j) & 1;
            s |= (uint64_t)v << u;
        }
        gsign[c] = s;
        gbent[c] = rank_alt(a) == 6;
    }
    for (int c = 0; c < 64; c++) {
        std::vector<std::vector<int>> a(4, std::vector<int>(4, 0));
        int k = 0;
        for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++, k++) a[i][j] = a[j][i] = c >> k & 1;
        uint16_t s = 0;
        for (int u = 0; u < 16; u++) {
            int v = 0;
            for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++) v ^= a[i][j] & (u >> i) & (u >> j) & 1;
            s |= (uint16_t)(v << u);
        }
        qsign4[c] = s;
        qbent4[c] = rank_alt(a) == 4;
    }
}

static void test_signs(int m) {
    int slot = D == 4 ? 0 : 1;
    int n = 1 << D;
    int vals[64];
    for (int u = 0; u < n; u++) vals[u] = u ? F[m][elems[u]] : 0;
    int quads = D == 4 ? 64 : (1 << 15);
    int w[64];
    for (int c = 0; c < quads; c++) {
        uint64_t s = D == 4 ? (uint64_t)qsign4[c] : gsign[c];
        bool bent = D == 4 ? qbent4[c] : gbent[c];
        for (int u = 0; u < n; u++) w[u] = (s >> u & 1) ? -vals[u] : vals[u];
        for (int h = 1; h < n; h <<= 1)
            for (int i = 0; i < n; i += 2 * h)
                for (int j = i; j < i + h; j++) {
                    int x = w[j], y = w[j + h];
                    w[j] = x + y;
                    w[j + h] = x - y;
                }
        for (int l = 0; l < n; l++)
            if (w[l] == -target[m]) {
                signsHit[m][slot]++;
                if (bent) bentHit[m][slot]++;
            }
    }
}

static void rec(int k, int lead, unsigned piv, const int16_t* sums) {
    // elems[0..2^k) holds the span of the first k basis vectors.
    int size = 1 << k;
    int slot = D == 4 ? 0 : 1;
    for (int p = lead + 1; p <= 9 - (D - k - 1); p++) {
        unsigned freeMask = ((1u << p) - 1) & ~piv;
        unsigned sub = freeMask;
        while (true) {
            int b = (1 << p) | sub;
            alignas(32) int16_t s[16];
            for (int t = 0; t < 16; t++) s[t] = sums[t];
            for (int i = 0; i < size; i++) {
                int e = elems[i] ^ b;
                elems[size + i] = e;
                const int16_t* a = AF[e];
                for (int t = 0; t < 16; t++) s[t] += a[t];
            }
            if (k + 1 == D) {
                leaves[slot]++;
                for (int m = 0; m < M; m++)
                    if (s[m] >= target[m]) {
                        kept[m][slot]++;
                        test_signs(m);
                    }
            } else {
                rec(k + 1, p, piv | (1u << p), s);
            }
            if (sub == 0) break;
            sub = (sub - 1) & freeMask;
        }
    }
}

int main() {
    for (int m = 0; m < M; m++) {
        if (scanf("%d %d", &weightOf[m], &modelOf[m]) != 2) { fprintf(stderr, "bad input\n"); return 1; }
        for (int i = 0; i < 1024; i++) {
            if (scanf("%d", &F[m][i]) != 1) { fprintf(stderr, "bad input\n"); return 1; }
        }
        assert(F[m][0] == weightOf[m]);
        // Parseval for an indicator: sum F^2 = 1024 wt.
        long long sq = 0;
        for (int i = 0; i < 1024; i++) sq += (long long)F[m][i] * F[m][i];
        assert(sq == 1024LL * weightOf[m]);
        for (int i = 0; i < 1024; i++) AF[i][m] = i ? (int16_t)abs(F[m][i]) : 0;
    }
    tables();
    // Expected counts: spaces, all quadratic signs, bent signs, for d=4 then d=6.
    std::map<std::pair<int, int>, std::array<long long, 6>> expected = {
        {{232, 1}, {23892, 9240, 9240, 14652, 13860, 0}},
        {{260, 1}, {274, 147, 147, 1373, 0, 0}},
        {{264, 1}, {137, 0, 0, 282, 0, 0}},
        {{268, 1}, {95, 20, 20, 602, 0, 0}},
        {{272, 1}, {64, 21, 21, 161, 0, 0}},
        {{272, 2}, {63, 6, 6, 231, 0, 0}},
        {{272, 3}, {11, 0, 0, 107, 0, 0}},
        {{276, 1}, {36, 3, 3, 162, 0, 0}},
        {{276, 2}, {1, 1, 1, 106, 0, 0}},
        {{280, 1}, {13, 1, 1, 51, 0, 0}},
        {{280, 2}, {36, 0, 0, 160, 0, 0}},
        {{280, 3}, {1, 0, 0, 37, 0, 0}},
    };
    for (D = 4; D <= 6; D += 2) {
        int m0 = 512 - (512 >> (D / 2));
        for (int m = 0; m < M; m++) {
            int b = weightOf[m];
            assert((584 - 2 * b) * (584 - 2 * b) >= m0);
            target[m] = b + (1 << (D / 2)) * (b + m0 - 584);
        }
        elems[0] = 0;
        alignas(32) int16_t zero[16] = {0};
        rec(0, -1, 0, zero);
    }
    assert(leaves[0] == 53743987LL && leaves[1] == 53743987LL);
    printf("Exhaustive scan of %lld four-spaces and %lld six-spaces\n", leaves[0], leaves[1]);
    for (int m = 0; m < M; m++) {
        printf("Core %d model %d: rank 4 spaces %lld signs %lld bent %lld, rank 6 spaces %lld signs %lld bent %lld\n",
               weightOf[m], modelOf[m], kept[m][0], signsHit[m][0], bentHit[m][0],
               kept[m][1], signsHit[m][1], bentHit[m][1]);
        auto it = expected.find({weightOf[m], modelOf[m]});
        assert(it != expected.end());
        const auto& e = it->second;
        assert(kept[m][0] == e[0] && signsHit[m][0] == e[1] && bentHit[m][0] == e[2]);
        assert(kept[m][1] == e[3] && signsHit[m][1] == e[4] && bentHit[m][1] == e[5]);
    }
    printf("All counts agree with the projection search\n");
    return 0;
}
