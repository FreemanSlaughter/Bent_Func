# A small-cost quartic at the rank-two model of 560

Use the first [varying-radical model](vary560.md) with x on ten bits and z the radical bit. Put

    J = B+zL,   B = 1+σ₃(x)+σ₄(x),   L = x₁(1+x₂+x₃).

Let E be the eight points where L=1, z=1 and x weighs one or two. They are zeros of J. For **any** quartic or lower V on eleven bits put

    H = V₀+V₁,   W′ = wt(V+1_E on J=0).

**Result.** If W′≤39 and wt V≤305, then either V=0 or

    V = L ℓ (z+p),

where ℓ is nonconstant affine and p affine on the eight coordinates y=(x₂,x₄,…,x₁₀). In particular every nonzero possibility has weight 128. The minimum W′ for a given nonconstant ℓ, minimized also over p, is 8 for one choice, 24 for sixteen and 36 for 128. All other choices cost at least 40. The only nonzero possibility at W′=8 is L(1+x₂)z. Even without the weight bound, W′≤39 implies H=Lℓ with ℓ affine, possibly constant.

The threshold 39 is sharp for this auxiliary statement. The quartic

    V=z(1+x₂+x₃)[(1+x₂+x₄)(1+x₂+x₅)+x₁(x₂+x₄+x₅)]

has weight 192 and W′=40. Its z derivative does not vanish off L. This example only concerns the restriction estimate, with no assertion of compatibility with the other Walsh conditions.

## A direct weight cap for the biased case

Use the [two channels](r10pairs.md), with T independent of z. Write

    F=A+zM,   R=T+M,   n=wt T,   m=wt M,   w=wt R,
    D=(X₁−X₀−4M)/8 mod 2,   K=A+M+D+MR.

Here n,w are 496 or 528 and m≥256. The polar P of M has rank two, while the polar Q of T and the polar Q+P of R are nonsingular. By [integer divisibility](linear11.md), X₁−X₀ has no terms of degree at least four modulo sixteen. Neither does the lift of 4M, as the degree-four coefficients divided by eight give Γ(P)=0 and all higher terms vanish. Thus D has degree at most three. The fourth part of K is Γ(Q)+PQ=Γ(Q+P). Thus K has weight at least 66 on R=0 by the [level bound](aff528.md).

The [checker](check_rank2low560.py) verifies the following local inequality for |Xᵢ|≤18, X₀≡2T+4A and X₁≡2T+4(A+M) modulo eight.

    X₀²+X₁² ≤ 512+136T−256[X₀X₁=0]−112(1−T)M−192K(1−R).

For the odd channel put d=2⌈wt x/2⌉−5 and q₀=⌈wt x/2⌉−1 modulo two. Let χ be the affine sign with exponent T+q₀. Take

    Z* = χ(d−4zL),     V=(Z−Z*)/8 mod 2.

The checker verifies d≡(−1)^{q₀}+4B modulo eight. Thus Z*≡(−1)^T+4J modulo eight. The template has sixteen normalized Fourier coefficients of magnitude one half and no others. As in the [second budget](pure448.md), this makes V quartic or lower and gives

    2⟨Z,Z*⟩−‖Z*‖² ≤ 8192.

Indeed the order-five and higher coefficients of an integer word with half-integral normalized Fourier coefficients vanish modulo sixteen by character expansion. The bound follows by Parseval since Z also has normalized coefficients bounded by one half. Locally (Z−Z*)²≤256−192V except that 512 more is allowed on E, the only points where |Z*|=7.

Use the mandatory zero on the X side, the (m+w−n)/2 indices with M=1 and T=0, and the sum of channel energies 2048·512. Summing both bounds yields

    192 wt V ≤ 192n−56(m+w)−256−192·66+8192+8·512
             ≤ 58624 = 192·305+64.

The rest of the proof is independent of this cap's derivation.

## Localizing H

Cut the ten-space with the two labels (x₁,x₂+x₃), ordered 00,01,10,11. Call 10 the special label * and denote the other three by 0,1,3. The B weights in order are 60,32,80,60. Write Hᵢ,Bᵢ for restrictions to the labels, with common coordinates y. On any nonspecial label the cost W′ includes at least the weight of Hᵢ outside Bᵢ.

On each of the pairs (0,1) and (1,3), B is the lift of the eight-bit quartic B₈ of [weight 46](split10.md), hence has weight 92. Its quotient maps are given below. The addition of a cubic or lower word cannot reduce this weight by the [eight-bit minimum](quartic8.md), applied on two transverse slices. Consequently each pair of H weights sums to at most 2W′≤78.

If the common cubic top of the Hᵢ is nonzero, each of the three weights must be 32 by the cubic minimum and the gap to 48. Their supports are parallel affine five-flats since their top volumes coincide. For all 97,155 three-dimensional normal spaces the checker finds that the maximum **sum** of their B intersections, allowing independent offsets, is 48. This uses Fourier inversion on the eight cosets. Hence W′≥96−48, impossible.

Thus each Hᵢ is quadratic or lower. A nonzero one among the three must have weight 64 by the quadratic weight formula. Also there is at most one nonzero, since if labels 0 and 3 both occur, each separately costs at least 32 outside B by the pair argument. Suppose one occurs. Its support is a six-flat meeting Bᵢ in at least 25 points. The checker tries the two independent normals and the four signs using the corresponding four Fourier coefficients. Exactly 56 choices have such an intersection, all of size 32.

On the special label J vanishes at z=B_* and the cost counts the support of

    U_* + B_* H_* + 1_E,

where Uᵢ denotes the restriction of V₀ and E now denotes its projection to y. Form the binary Gram matrix of 1 and the eight coordinates evaluated on this support. It is unchanged by adding a polynomial of degree at most five to the displayed word, by summing monomials. The sum of the four H restrictions is affine because H has degree at most three. Thus only the single six-flat times B_* and E affect the matrix. The checker verifies rank eight for all 56 choices. The cost is at least 32+8=40.

This proves H=Lℓ for affine ℓ. Now only E contributes to that Gram matrix, still of rank eight.

## Enumerating the two pairs

Write n₀ for the sum of the weights of U₀,U₁,U₃ and a for their total weight outside their respective B words. Since H vanishes there, the contributions to wt V and W′ are 2n₀ and 2a. Thus n₀≤152 and a≤15 by the special Gram estimate. If n₀>88, then ℓ=0 because nonzero ℓ costs at least 128 in wt V.

In the first pair use x₂,…,x₉ as eight output bits, complementing all when x₁₀=1. In the second pair use x₁,x₄,…,x₁₀, complementing all bits unconditionally. Both affine maps onto eight bits pull back B₈ to B, as checked directly. For B₈ complete its eight input bits to ten by appending their parity and a zero. It indicates the empty set and the pairs on even subsets of ten points modulo complements.

On either pair the U word is constant on the two-point fibers. Otherwise the fiber derivative is nonzero cubic or lower on eight bits. It has weight at least 32 and at least half this outside B₈ by the eight-bit minimum. This contradicts a≤15. Therefore U descends to a quartic or lower word on eight bits, with at most seven ones outside B₈.

Here are the finite enumeration details. A quartic word on eight bits is exactly one whose support columns of all 93 monomials through degree three sum to zero, by degree and complementary dimensions. Eliminate the 46 columns inside B₈, retaining their coordinates to lift solutions. The column kernel there has dimension one, generated by B₈. Thus every outside pattern whose reduced sum is zero gives two words.

The 210 outside sites are four-subsets of the ten points. Permutations act affinely and preserve B₈. No weight-one pattern survives. For any pattern of sizes two through seven take two of its sites to a prescribed first four-set and one prescribed second four-set for each of the four possible intersection sizes. The remaining at most five sites are covered by matching all sums of at most two columns against all sums of at most three. Undo these permutations, first moving the second four-set with the first fixed and then moving the first. This suffices since all patterns with a fixed initial pair were enumerated. There are 80 nonempty patterns containing the first four-set, and 2473 patterns overall including the empty pattern.

Match the two quotient words on the common label 1, retaining n₀≤152 and a≤15. The counts by (n₀,a) are

    (0,0)           1      (152,0)        1
    (32,10)       112      (140,10)     112
    (32,14)       560      (148,14)     560
    (56,14)        16      (124,14)      16

## Special-label test

The fourth word U_* equals U₀+U₁+U₃ plus a quadratic or lower word, since U has degree at most four. Thus on that label the errors have the form

    f + quadratic,      f = U₀+U₁+U₃+B_* ℓ+1_E.

For every matched triple with a>0 and every allowed ℓ, the checker finds a nonzero difference direction in the y variables where Δf has distance from affine words greater than 2(39−2a). It uses the absolute peak of the transform of the sign of Δf. Adding a quadratic cannot change this distance, while a binary difference weighs at most twice the original weight. Hence these triples are impossible.

At n₀=152 the three words coincide with the three B restrictions. Their sum has degree four, so U_* cannot vanish. But 2n₀=304 and ℓ=0, leaving no room for even one double point. It remains that n₀=0, hence U_* is quadratic or lower.

For ℓ=0 a nonzero U_* weighs at least 64, giving W′≥56. For ℓ=1, B_* has distance at least 56 from quadratics, again by a directional derivative test. On every affine hyperplane of the eight bits the corresponding distance is at least 16 by the same test restricted to tangent directions. The checker evaluates each restricted derivative sign extended by zero and takes its largest absolute Walsh coefficient, since affine words on the hyperplane extend.

For nonconstant ℓ, if U_* is nonzero on ℓ=0 it costs at least 32 there before the E correction. On ℓ=1 the distance bound contributes at least 16. Thus W′≥32+16−8=40. Consequently U_*=ℓp for affine p, yielding exactly the stated form. The checker tests all 510 nonconstant ℓ and 512 affine p against W′ and verifies the reported minima.

Run with Python 3.10 or newer, NumPy 2 or newer, and assertions enabled.

    python3 check_rank2low560.py
