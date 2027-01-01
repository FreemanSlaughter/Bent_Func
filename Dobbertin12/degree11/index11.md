# No factor from the index plane

Under the hypotheses of minimum11.md, now with wt(J)≥384, none of the six affine ten-flats defined by the three nonzero linear forms x,y,x+y is disjoint from the support of J. Equivalently each of the four index cells except possibly one meets that support.

Suppose otherwise. Since J has degree three, its vanishing on such a hyperplane makes its restrictions on both parallel ten-flats quadratic or lower, by factoring out the complementary affine indicator. The same holds for F as F+J is quadratic. The two ten-flats consist of a fully active flat with T=1, and a partially active one containing just one active nine-cell. Write 2k for the rank of F on the full flat and 2j for its rank on that nine-cell, so 0≤k≤5 and 0≤j≤4. Its rank on the zero cell is also 2j, by parallelism. Thus h=|D|≥h_j=256−256/2^j.

Use a,b as in minimum11.md. Translate J away from the fully active ten-flat as in that argument. The quartic parity sum on this flat has leading divided square of the rank-2k form: the normalizing signed character changes F at most by an affine function there, and T is constant. In particular a+b≥W(k), where W=(0,0,64,128,184,232). Therefore, for any 0≤c≤1,

    d₀+c d₁ ≥ 7h_j/128 + 1/8 + c(21+3W(k)/32).             (1)

Here 21 is the cost of 384 points of J, and the extra 1/8 is at the origin.

The two ten-bit Walsh spectra of φ have respective magnitude profiles

    A=1024/2^k on 4^k positions,    B=512/2^j on 2·4^j positions,

and are zero elsewhere. The combined spectrum pairs corresponding entries by sums and differences. Its absolute sum divided by 1024 is at most 2^{k+1}+2^{j+1}, giving

    d₀+d₁ ≤ 2^{k+1}+2^{j+1}−2.                               (2)

For k=5, or for k=j=4, use a threshold of 32 on the unnormalized spectrum. Let E be its total absolute excess over 32 (sum of positive parts) divided by 1024. For k=5 a paired entry of the first spectrum always has magnitude 32, so the two absolute excesses are at most 2B when the second entry is present. If j=4 they sum to precisely 32 there. For k=j=4 an entry of magnitude 64 gives total excess 64 irrespective of whether the second entry is present. All other positions contribute zero. Thus E≤2^{j+1} for k=5 and j≤3, and E≤16 for j=4 and k≥4. The Fourier budget now gives

    d₀+d₁ ≤ M/32 + E + 2ρ − 4,
    d₀ + (7/8)d₁ ≤ 239/8 + E,                              (3)

since M=1028+4d₁−8ρ and ρ≤1. Subtract (1) with c=7/8 from (3) in these special cases, and subtract (1) with c=1 from (2) otherwise. The upper bounds on this difference in units of 1/32, with rows k=0,…,5 and columns j=0,…,4, are

    -612  -772  -756  -556   -72
    -548  -708  -692  -492    -8
    -612  -772  -756  -556   -72
    -548  -708  -692  -492    -8
    -204  -364  -348  -148   -27
    -181  -341  -325  -125  -153

Every entry is negative, a contradiction.
