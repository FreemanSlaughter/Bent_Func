# Balanced parity at the first varying weight

**Proposition.** In the degree-eleven rank-ten problem, t=1024 and w=532 are incompatible. This proof uses the [boundary reduction](boundary532.md), including the last two binary digits there. We write P for its P₀. The [last comparison](cells532zero.md) completes the proof below. A hat is the unnormalized transform. All polynomial identities between binary words are over the binary field.

## Four eight-bit sections

Put e=(x₁,x₂), L=x₁x₂ and y=(x₃,…,x₁₀)+(x₁+x₂)1⁸. Denote e=11 by S. With k=wt y, define

    A=[k≤2 or k≥7],   Q=⌈k/2⌉ mod 2,   γ=(−1)^Q,
    d₈=2⌈k/2⌉−5,     δ=[y=0].

Use G=r₀d and E from [the balanced proof](bal10.md) in the 464 row. The following identities follow by substitution, checked also on the full space.

    B=A+LQ,       E=δ+LA(1+Q),       q=Q+L+η,
    γ(−1)^L G=−d₈−2L,        −γd₈=1−4A+8δ.

Here η is affine, by the polar of q. Keep M=L or L+x₁ as in the boundary reduction. Put U=F₀+B, a quadratic or lower word, and D=F₀+qM. Then

    D=A+K,        K=U+LQ+qM.

Each Kₑ is quadratic or lower in y. If p is the polar of U restricted to y, the four polars pₑ are all p when M=L. When M=L+x₁ there are two copies each of p and p+pol Q.

Let Γ denote the exterior divided square. The boundary words π,V give

    X₀ ≡ 2q + 4(−1)^q F₀ + 8π + 8(1+q)(P+MF₀),
    Z₀ ≡ (−1)^q (1−4B) + 8(E+V)                            (mod 16).

For X₀ at q=0 use i=v−a, and at q=1 use a. The coefficients of X₀+Z₀ in orders four and higher vanish modulo sixteen. Lifting F₀−B=U−2BU in the integers therefore gives, modulo binary cubics,

    π = E + V + BU + qU + Γ(pol U) + (1+q)(P+MF₀).                (1)

On a section P is affine. There U=K+LQ+Mq, and Γ(pol U) equals Γ(pₑ)+(L+M)(A+QK) modulo cubics, since A represents Γ(pol Q). Substitution in (1) gives

    πₑ = Wₑ + Vₑ modulo cubics,    Wₑ=δ+(A+Q)Kₑ+Γ(pₑ).          (2)

In particular every πₑ has odd weight. In evaluating (2), replacing Q by the elementary symmetric quadratic changes the result by at most a cubic.

## Bounding the section weights

Let Mᵢⱼ(W) contain the binary sums on W of products of monomials of degrees at most i and j, respectively. Define

    r=2 rank M₁₂(Wₑ) − rank M₁₁(Wₑ),   s=rank M₂₂(Wₑ),
    j=rank M₂₂(Vₑ).

The last matrix is common to all sections since V has degree at most four. It vanishes outside the quadratic by quadratic block and is alternating. From (2) the first two moment matrices used in r are unchanged for πₑ. The affine evaluation space on πₑ has dimension at least rank M₁₂ and its radical has dimension equal to the dimension of that space minus rank M₁₁. Their dimensions sum to at most wt πₑ. For M₂₂ we use the triangle inequality for rank. In comparing πₑ with Wₑ, the constant pivot equals one and their first rows coincide, so removing this common pivot improves the reverse inequality by two. Altogether

    wt πₑ ≥ max(r, s−j, j−s+2).                                  (3)

The [Python verifier](check_cells532.py) first adds the following bounds to the [earlier comparison](check_bal532.py) when P=0. Let b count ones of V outside S. Each bound uses the stated lower bound on b.

| Assumption | Certified upper bound |
|---|---|
| b≥48 | wt π≤28 |
| b≥72 | wt π≤19 |
| b≥120 | wt π≤0 |

These comparisons can use M=L on the X side. Multiply a,i by the signed character (−1)^(M+L). This preserves D, π and P, and multiplies u,v by that character. The inequalities for v use all two-bit characters. The bounds involving c and u remain valid because each test on the difference channel has Fourier magnitude 32, even with independent signed characters on the two tests. No further coefficient divisibility is inferred from this normalization.

If P is nonzero, V is supported on S by the boundary reduction and j=0. Otherwise, for j>0 every section of V has weight at least 16. The least weight among the three outside sections is below 40. If it equals 16 the corresponding support is an affine four-flat, so j=6 by pairing complementary quadratic monomials on that flat. If larger it is at least 24 by the Reed–Muller gap. Then wt π≤19, so a section of π has weight at most three by oddness. Also 6≤j≤24. Indeed a nonzero fourth part gives six independent complementary pairings. The affine evaluation space on the smallest outside support is in the radical of the degree-two Gram matrix and has dimension at least six, or at least seven above 32 points. Thus j≤max(32−12,39−14), rounded down to even.

The [moment enumeration](check_cells532.cpp) verifies (3) exceeds three for every 6≤j≤24 and every polar and affine correction. This excludes the last alternative. For j=0 the fourth part of Vₑ is zero. Equation (2) then allows majority decoding. Whenever wt πₑ≤15, taking derivatives in the variables of each monomial of degree three recovers the unknown cubic coefficients by majority because at most 8·15 values can be corrupted. Remove these terms and descend to degree zero. The weight returned, capped at 17, is therefore a lower bound by oddness. We use the larger of this and (3).

## Exact finite comparison

Represent y by the even ten-set (y,parity(y),0) modulo complement. Permuting the ten positions preserves A, δ and the polar of Q. Hence it preserves the moment tests and the divided square modulo cubics. The C++ program first constructs the 12346 unlabeled graphs for p on eight coordinates by adjoining a vertex in all ways and canonically ordering within equal degrees. Transpositions with the final two positions give 436 groups of representatives under the larger action. The search need only keep one graph from each group. Each graph allows 512 affine corrections per section. In the mixed case the complementary graph provides the second pair.

Take j=0 or 6 and four sections of total lower bound at most 44 or 28 respectively. For nonzero P require j=0 and a total of at most 22 by the boundary bounds and evenness. The sections with identical polar can be taken unordered. Indeed every permutation of the four labels is affine. After relabeling X, the resulting M differs from L by an affine function of e and we can again apply the sign normalization above. For the joint tests only the multisets of Fourier magnitudes for the X test and the constant magnitude 32 for the Z test matter. The Z data retain their original labels.

For g=(−1)^(D+L) impose the exact section weights of D, the section floors on π and the inequalities

    Σ gv ≤ Σ |hat g|,
    4 Σ gu + a Σ c ≤ Σ max(4 |hat(gR)|,32a),     0≤a≤12,

where R=(−1)^q, with the appropriate affine change on the X side. The latter follows by testing the disjoint difference spectra one frequency at a time. The absolute values for gR are those of (−1)^(D+Q) up to a permutation. For j=6 also impose b≥48.

The verifier uses [integer multipliers](cells532.json) and the local maximum formula of the [balanced proof](bal10.md). For speed, when the left sides coincide it precomputes the contribution independent of the varying right sides.

**Correction to the earlier enumeration.** For (2) the decoder must use the fixed word A in the product (A+Q)Kₑ. Its previous implementation reevaluated A with the polar added, so the inferred Kₑ lost its quadratic terms. The verifier now takes A from `T8(0)` and forms Kₑ from that A and the full Dₑ. The old final exclusions are superseded. Rerunning the joint tests leaves **18,990 of 192,934** tuples. All have P=0, and 15,078 are mixed.

## Additional counts on S

Since H is zero or L, the restriction of H₀ to S is Q plus an affine function. Group the 512 possibilities by the three counts of its ones where G is 1, −3, 5, respectively. The verifier obtains ten triples. The triples (36,84,0) and (126,1,9) each have a single realization, respectively Q and Q+1.

Use the boundary comparisons with P=0 and H zero outside S. Impose the three counts and

    |Σ Gl| ≤ 6144,      |Σ L(−1)^H₀ c| ≤ 1024,      |Σ L(−1)^H₀ l| ≤ 1024.

Indeed Rr₀ is a signed character, and the normalized Fourier coefficients of d have absolute sum six. This gives the first inequality by the bound on the spectrum of Rl. The sign on S in the two remaining tests agrees with R up to a constant sign. The normalized coefficients of the flat indicator L have absolute sum one, so the bounds follow from the spectra of Rc and Rl. These tests use the original Z coordinates and require no alignment with the order of X sections.

If V is nonzero its weight is at least 64. For each triple the [integer certificates](cells532.json) then give

    wt π ≤ 24,     22 wt π − wt D ≤ 143.

Only the following four tuples satisfy both inequalities using the section floors on π. In each, all four corrections are identical and M=L. The mask lists the polar entries in the order used by the C++ checker. The remaining index specifies the affine summand of Kₑ by its linear mask and the high constant bit.

| Polar mask | j | Affine index | Floor on wt πₑ | wt Dₑ |
|---:|---:|---:|---:|---:|
|0|0|0|1|46|
|26755104|6|256|5|94|
|129987361|6|252|5|86|
|262042400|0|252|3|74|

Add the total floor and the exact weight of D in each row. When j=6 add the lower bound of 48 on wt V outside S. The certificates give wt V≤69 and at least 53 ones outside S for either row with j=6. By the quartic weight gap V must be a six-flat indicator. All sections are nonempty as their fourth parts are nonzero. The flat therefore projects onto the four labels with equal fibers, giving exactly 48 ones outside S, impossible.

For j=0 the certificates give wt V<128. We show below that V has degree at most three, contradicting its assumed nonzero weight.

## A common polynomial identity

For any row of the table, K depends only on y and U=K+L(Q+q) is quadratic or lower. Since Q+q=L+η with η affine, any y term in η would give a nonzero cubic in U. Thus β=q+Q depends on e alone. This same condition holds whenever H₀=Q on S, even for a mixed tuple, since H is constant on S.

Assume P=0 and β depends on e alone. Put b=M+L and U′=K+bQ=U+Mβ. Then U′ has degree at most two. Modulo cubics, (1) becomes

    π = V + δ + bA(1+Q) + (A+Q+bQ)U′ + Γ(pol U′).             (4)

Indeed Mβ depends on two bits, so the divided square of its polar is zero. The cross term in Γ(pol U) is MβU′ modulo cubics. In (1) the terms independent of U′ apart from V and E reduce to MA(1+Q), since

    (B+q)Mβ + (1+q)M(B+Mβ) = MB(1+Q) + Mβ ≡ MA(1+Q) modulo cubics.

The coefficient of U′ becomes B+q+Mβ+(1+q)M, equal to A+Q+bQ up to the affine word β+M. This proves (4).

The right side of (4) is independent of β. Also replacing Q by Q+α with α affine replaces U′ by U′+bα. The divided square changes by bαU′ modulo cubics since bα has decomposable polar or zero polar. Substituting and using b²=b, the full change is αU′ modulo cubics and hence vanishes. Consequently the eight-bit coordinate permutations in the even ten-set model preserve (4) modulo cubics.

For the two j=0 rows, Vₑ is cubic or lower and b=0. Thus any two π sections differ by a cubic or lower word by (4). A nonzero such difference would have weight at least 32, exceeding the total weight 24 allowed for π. Hence π is independent of e. By (4), V is congruent modulo cubics to a word depending only on y. Restricting to a section shows that word is cubic or lower, so V is cubic or lower on all ten bits as required.

## The branch V=0

Now suppose V=0 and H₀ differs from Q on S. For all nine remaining triples the certificates give

    wt π ≤ 23,     22 wt π − wt D ≤ 42.

Only the two j=0 rows of the table survive. In both cases β depends only on e as shown above. Hence H₀=Q+1 on S. The comparison with the corresponding triple (126,1,9) is infeasible, again by an integer certificate.

It remains to consider V=0 and H₀=Q on S. The [final comparison](cells532zero.md) uses the full list of 18,990 tuples and (4). Run [the combined script](verify_progress.sh) with assertions enabled to regenerate the list and verify all multipliers.
