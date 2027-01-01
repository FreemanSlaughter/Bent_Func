# Biased T with both residues independent of the radical

Continue with [the degree-eleven normalization](allranks.md) at rank ten. Take w=464, 520 or 528 and t=992 or 1056. By the [first weights](quartic10.md) and [two additional classes](form10.md), J ignores the radical variable z and is one of the three stated ten-bit words B. We exclude every case in which F also ignores z.

## Coordinates

Write x for the ten core bits. We may use B itself for J and its displayed quadratic Q, up to a constant, for T. At weight 464 take B=1+σ₃+σ₄ and Q=σ₂ in elementary symmetric notation. Indeed, after the linear choice of coordinates, independent translations of x on each half put J and T in the stated forms. First translate both halves so T has the desired form, transporting the distinguished zero of X. Then use the [odd-half translation](weight768.md) with its common signed character. This leaves T unchanged and translates J. All Fourier magnitudes, disjointness, lifting divisibilities and the occurrence of a zero in X are preserved. In particular F=B+U for a quadratic or lower word U on the ten bits.

Let n=t/2, l the number of inactive core points with F=1, and c the unnormalized transform of T(−1)^F on the core. Thus h=2l. All c are four modulo eight. Indeed the weight of F plus an arbitrary linear term on T=1 is constant modulo four throughout this family. The change from B by a quadratic or lower word V is wt(TV)−2 wt(TVB). The first weight is a multiple of eight by taking the half-sum of the quadratic weights of T and V minus that of T+V. The second is even by degree. Direct counting for B on each level gives two modulo four. The same statement holds on the opposite level.

## A discrete Fourier bound

Write u for twice the normalized transform of X on frequencies with zero z component. Its entries are 0 or ±1. An occupied frequency costs 64 from the upper bound on 2Nρ by disjointness, where N=2048 and ρ is the mean of (−1)^T Z. Indeed T has sign spectrum supported exactly there with magnitudes 1/32. The [shifted energy estimate](weight768.md) for φ=T(−1)^F requires

    144n + 224l − 4 Σ (cᵢuᵢ−16 |uᵢ|) ≤ 136n+63488−112w−256.

This uses 112 per J one and inactive F one and 256 at the zero of X. The best unconstrained choice u* is sign(cᵢ) at magnitudes above 16, zero elsewhere. Since

    4 max(0, |cᵢ|−16) = (cᵢ²−min(cᵢ²,(|cᵢ|−32)²))/16,

the left side is at least 80n+224l+1024, by Parseval and the congruence. This gives the first cutoff on l.

The unnormalized transform of u equals X(x,0)+X(x,1), of magnitude at most 36. Let E be the largest absolute value of the transform of u*, attained k times at points of affine span dimension r. Let d be the minimum of the distances from |cᵢ| to 16. It is 4 or 12 by the congruence and Parseval. Each unit change in u costs at least 4d. Thus add at least 4d times b=max(0,E−36). The following refinement uses simultaneous peaks.

At the k peak points we need a combined signed reduction of at least kb. Each unit change contributes at most k, or at most k−2 if it fails to point inward at every peak. At most m=1024/2ʳ different characters can point inward at all peaks, allowing either orientation. Indeed the relative signs prescribe the character on all r independent differences. A reversal from an occupied sign to its negative costs 8|cᵢ|, at least 4d times four since |cᵢ|≥20 and d≤min(12,|cᵢ|−16). For k≥3 this pays for the second unit even at the reduced rate k−2, since k/(k−2)≤3. Formally, count a reversal as one unit and three extra units of capacity k−2. Thus for k>2 and b>m the number of required cost units is at least

    m + ceil(k(b−m)/(k−2)).

The rounding is valid because this count of units is integral, charging one for any single change and four for a reversal. In all cases this estimate replaces the bound b.

## The finite comparison

The [checker](check_tenzero.cpp) splits the ten bits into eight and two. It uses the first two blocks from the additional classes, of free dimensions 6,2 or 4,4. At 464 it uses two blocks of 6 and 2 ordinary free coordinates and the remaining two bits. Permuting the elements within each block preserves T and B, and the two equal blocks can be exchanged. On a block of even subsets the basis consists of each free point paired with the last point. These permutations induce linear substitutions. For each diagonal block of the polar of U the program retains one representative under all the permitted permutations and records its stabilizer. Enumerate the mixed block of the eight-bit polar under the two stabilizers. Changes to a polynomial below its quadratic part are harmless since all lower terms are tried.

For this eight-bit polar, transform the four signed inactive sections after inserting the chosen quadratic. On the four sections the added linear terms have masks u,v,w,u+v+w in that order, since the slopes depend affinely on the two remaining bits. The four sign choices are independent. A common negation lets us use absolute total correlation and eight relative sign choices, since the cutoff gives a strictly positive correlation. The four individual peaks upper-bound the absolute sum. In listing the first three masks, use the absolute values already chosen plus the peaks on all remaining sections to prune. For every assignment above the cutoff, the active transform is obtained by the corresponding shifts and signs and the four-point Walsh transform.

Only two records survive. They have w=464, n=496 and l=66. Direct reconstruction, including the overall sign, gives F=B or B+T. The checker tests this pointwise.

## The last two records

Let k be the weight of the ten-bit x, p its parity, and χ=(−1)^p. Multiply Z by −χ. Multiply X by χ if F=B and by −χ otherwise. Call the results Z′ and X′. Their spectra remain disjoint. Checking k=0 through 10 gives

    Z′ ≡ d = k+p−5,       X′ ≡ d′ = k−p−4     modulo eight.

Indeed these follow from Z≡(−1)^T+4B and X≡2T+4F. Both d and d′ have normalized spectra on precisely the same twelve characters, each of absolute value 1/2, by expanding k and p. They have mean squares three. The quotients (Z′−d)/8 and (X′−d′)/8 are integer words of degree at most four modulo two by coefficient divisibility in order five and above. Write a for their combined number of odd entries and b for their combined number of zeros. We have b≥1 since X has a zero and |d′|≤6.

Each quotient has magnitude at most two except possibly at k=10 in the X′ quotient, where magnitude three is allowed at two positions. Denote by e the number of such exceptions. The square of a quotient value is four minus three times its odd indicator minus four times its zero indicator plus eight times its exception indicator. Consequently

    2048 = 4 E[X′²+Z′²] = 2024 + 8 E[X′d′+Z′d] − 3a/8 − b/2 + e.

The correlation is at most three by disjointness on the twelve frequencies. If a>0 then a≥128 by the degree-four minimum distance on eleven bits, more than covering e≤2. Otherwise e=0. In either case b≥1 makes the right side strictly less than 2048. This completes the exclusion.
