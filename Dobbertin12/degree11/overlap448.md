# Weight 448 when the index plane meets the six-coordinate span

By [nofactor.md](nofactor.md) and the Kasami–Tokura classification, the only remaining possibility for w<512 is w=448 with J the sum of indicators δ(a)+δ(b) of specified values on disjoint triples of coordinates a,b. The six constituent linear forms are independent. Let V be their span in the dual of the eleven-dimensional space, and let I be the plane of linear forms specifying the two index coordinates of T. If I meets V trivially, [split6.md](split6.md) applies. We treat both possible nonzero intersection dimensions. This completes the bound **w≥512 in rank two**.

Use [check_overlap448.cpp](check_overlap448.cpp) with C++17, optimization and assertions enabled. We classify F first on eleven bits, allowing the index plane to move. Since F+J is quadratic or lower, the same reduction as for the nine-bit normal forms in split6.md applies with five auxiliary coordinates u. Up to an affine summand, F becomes

    δ(a) + δ(b)
      + ∑ u_{5−2s} u_{4−2s}                        (0≤s<g)
      + ∑ a_s u_s                                  (1≤s≤i)
      + ∑ b_s u_{i+s}                              (1≤s≤j)
      + ∑ (a_{i+s}+b_{j+s}) u_{i+j+s}              (1≤s≤d)
      + ∑ a_{i+d+s} b_{j+d+s}                      (1≤s≤k),

with one-based coordinate labels and centers at zero. Here 0≤g≤2, 0≤j≤i≤3, 0≤d≤min(3−i,5−2g−i−j), 0≤k≤3−i−d. These give 71 representatives, without requiring inequivalence. The operations are completion of the g pairs in u, changes of coordinates within the two triples and the remaining u space, removal of mixed terms by shearing u, and translation of the triples to absorb pure quadratic terms on them. In particular V remains the span of the first six dual coordinates, and J retains its indicator form with possibly translated centers. These affine changes only parametrize the counting argument. We retain the origin cost at the original point, and consider all possible affine placements of the T=0 cell.

## Flat bounds

Use the notation A,B,h,C and the 49 families of parallel nine-flats from the vanishing-flat argument of split6.md. Its averaging works without any assumption on the intersection I∩V. Indeed on each flat one fixes one linear coordinate of each triple, so F and F+T restrict to quadratics. The sign normalization in translating the odd half adds only a possible index quadratic toggle and lower terms. The vanishing flat in each family is taken relative to the actual centers of J. The 196 restrictions of F use all affine placements regardless of the centers.

Write W=(0,0,32,64,92) and let G sum W(j)+W(k) over the 196 flats, for the polar half-ranks j,k of F and F+T there. Thus

    L=G/98 ≤ C+(1024−C)B/784,       C=A+h/2.

Use only A≥0 here. If m is a lower bound for h and c=m/2, with 0≤m≤256, we obtain

    128(d₀+d₁) ≥ 7·448 + m + 16 + 12[c+784 max(0,L−c)/(1024−c)].     (1)

For L>c this follows by weakening the coefficient of B to (1024−c)/784≥1 and taking C≥c. The left side is integral by the defect formulas, so round up.

To compute G for a given plane with basis x,y, diagonalize the polar form on each nine-flat into j pairs and a radical. Adding T adds the alternating form x∧y. If the restrictions of x,y to the radical span dimension two, then k=j+1. If dimension one, k=j. Indeed a single radical pairing cancels the remaining mixed term by a shear, and in dimension two the whole new pair can be taken in the radical by changing the complement. If both restrictions vanish, k=j−1 precisely when x,y pair to one in the inverse symplectic form on the nonsingular quotient; otherwise k=j. This follows immediately by taking the first nonzero form as a paired coordinate and checking its partner. The checker stores the two restrictions and the inverse pairing data by symplectic elimination.

## Fourier comparison

The unshifted defect estimate in split6.md gives 128(d₀+d₁)≤6656. For φ=T(−1)^F let S(v) be the sum of the largest v unnormalized absolute Fourier coefficients, linearly interpolated. We also use

    128(d₀+d₁) ≤ S(1020+floor((6656−16−7m)/32))/8 − 256.             (2)

Indeed the initial right side is S(M)/8+256ρ−512 where M=1028+4d₁−8ρ and ρ≤1. Beyond 1020 slots the slope of S is at most 56 by Parseval. Therefore replacing ρ by one increases this bound. Moreover 128d₁≤6656−16−7m, and 1020+4d₁ is an integer by the mask parity calculation in nofactor.md. This proves (2).

Encode dual vectors as integers with V the low six bits. Every index plane meeting V has a unique ordered pair 0<x<y<x+y in its three nonzero vectors, using binary addition for x+y. Then x<64, and y<64 precisely when I is contained in V. There are 651 planes inside V and 62,496 meeting it in a line.

For each affine placement of the zero cell, take the unnormalized Walsh transform of the representative sign. A further affine summand only permutes the frequencies and possibly changes all signs. On each coset of I collect the four coefficients in order t,t+x,t+y,t+x+y, divide by 16, and multiply them respectively by 1,ε,η,εη with the two signs determined by the zero cell. Divisibility by 16 follows by expanding a cubic sign on eleven bits and is checked. Write the results as s₁,…,s₄ and their sum as q. Multiplication by the indicator of the zero cell averages these four signed entries, up to a sign. Consequently

* the best lower bound on the weight h over all affine summands is m=256−2 max |q| over these cosets;
* the four absolute Walsh coefficients of φ divided by four are |4sᵢ−q|.

The enumeration may discard m<64 since in that case the restriction to the zero cell fails to be genuinely cubic, contrary to quadraticcells.md. Before computing individual cosets it also uses the cheaper lower bound max(64,256−max|Walsh(F)|/2) for m.

In all 4,483,437 profile and plane pairs, every possible placement of the zero cell violates (1) against either (2) or the unshifted estimate, or fails the cubic restriction. This excludes the remaining weight 448.
