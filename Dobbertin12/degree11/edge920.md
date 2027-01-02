# A contraction identity for third divided powers

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**The rank-two case forces a constant second difference on its distinguished plane. This excludes the entire weight 920.** The final case at D=412 requires no enumeration of exceptional supports.

## The identity

Let A be any alternating three-form on an eleven-dimensional binary space. Write Ξ for the bivector dual to the third divided power A^[3]. In coordinates, Ξᵢⱼ is the parity of the partitions of the nine coordinates complementary to i,j into three active triples of A. Then

    i_Ξ A = 0.

Indeed the coefficient at k is the sum of Ξᵢⱼ Aᵢⱼₖ over unordered pairs i,j avoiding k. A contribution consists of four distinct active triples covering all eleven coordinates with only k repeated. Every such configuration occurs exactly twice, since either of the two triples through k can be distinguished as the triple containing the chosen pair. This proves the identity. The same argument works in dimension 3m+2 for the bivector dual to the mth divided power. The identity also follows by contracting the identically zero (m+1)st divided power by a single vector and using the divided-power product rule.

Write V for the image of Ξ and decompose Ξ as the sum of k elementary wedges on a symplectic basis of V. The sum of the k corresponding double contractions of A vanishes. Hence in rank two, for a basis v,w of V and **any** cubic q with top A, the Boolean difference ΔᵥΔ_w q is constant. Its linear part is the double contraction. In rank four the two double contractions agree. Restricting this equality to V shows that A vanishes on V, since each triple of basis vectors contains exactly one full symplectic pair. Thus on the sixteen-point fibres of V the phase is quadratic or lower, and its two polar coefficients along the chosen symplectic pairs differ by a constant independent of the fibre.

## Excluding 920

Use the [weight-920 reduction](upper712.md#a-second-projection-and-the-remaining-type-at-920) with the [two congruences](differences712.md). It reduces w=920 to rank two, p=512, D=412 and c=100. The [small-slack proof](upper712.md#using-the-small-slack) uses only these parameters to show that ΔᵥΔ_w q cannot be constant. For clarity, the total available slack is

    12(41216−84D−65c) = 1296.

The sign product on the four-point fibres of V is constant by the identity, including after character modulation. A positive product would cost at least 24c=2400. For negative product every fibre sum has magnitude two, forcing the energy of x on the odd nine-flat to equal 1024. The spectral inequality then charges at least

    28·(512+(4096−1024)/4−1024−D/2) = 1400.

Both contradict the available slack. Thus **w≤912**, given the earlier upper-end exclusions and the step size eight.

More generally at rank two and p=512 the entire parameter range must satisfy at least one of

    12(41216−84D−65c) ≥ 24c,            for positive sign product,
    12(41216−84D−65c) ≥ 28(256−D/2),   for negative sign product.

This implication holds independently of the residue weight. The two pointwise slack estimates are verified by the [existing arithmetic checker](check_upper712.py).

## Determining the sign at minimum inactive weight

In rank two with b=4, the inactive support S is a translate of V. Indeed its four points sum to zero, so it is a plane, and the affine Gram pairing determines its direction. As T vanishes on S, the second difference of T on V is zero there and hence everywhere by the identity. When the spectrum of r is even, the constant second difference of q on V is consequently w/8 modulo two. In fact the [four-set expansion](../spectral/odd.md) gives

    (hat r(0) − (2048−2w))/16 ≡ ⟨Ξ, (q+T)₂⟩   mod 2,

where the subscript denotes the quadratic part. The four-cubic terms cancel and the remaining covers consist of a quadratic and three disjoint triples. The pairing is precisely the difference of the two constant second differences. In particular at w=912 with b=4 one must use the positive sign-product bound.

## No radical at small correction weight

**Suppose Ξ is nonzero, c<112 and q has no nonzero linear structure. Then the cubic part A has zero radical.** This condition uses no information on w.

Otherwise let d be a radical direction, with corresponding coordinate z. Then q=f+zl on ten remaining coordinates, where l is affine and nonconstant. Let h be its linear part. By the [integer expansion](b21_672.md), C is the sum of pair products of the monomials of q up to a polynomial of degree at most four. Thus the first difference of C along d, viewed on the ten-bit quotient, is lf plus a polynomial of degree at most three. Indeed the cross terms between the monomials of f and those of zl contribute lf, and the pairs inside zl contribute degree at most two on the quotient.

This difference has weight at most c. Its restrictions to the two levels of h have degree at most three, with their cubic parts differing by the restriction of A to the direction h=0. As the minimum nonzero cubic weight on nine bits is 64, at most one restriction is nonzero. By the [small-weight description](nine648.md), the cubic part of that restriction, if present, is zero or has a linear factor, since its weight is below 112. Consequently A on the quotient can be written hP+ℓQ with linear ℓ and two-forms P,Q. Such a form has zero third divided power, since every triple meets one of the two designated coordinates in an adapted basis. This is a contradiction.

In particular all nonzero derivatives of T have weight at least 256 on their ten-bit quotients, by the quadratic weight formula.

## Exceptional positions for w=912

Use the notation of [the upper-end calculation](upper712.md#excluding-rank-two-at-928). Suppose the even spectrum has rank two and p=512 or rank four and p=768. Then

    D = 399+3b/4+|J|/2+|Z|,         |Z|≥1.

Here b≥4 in rank two and b≥6 in rank four by the affine Gram argument. Thus D≥404 and equality with 404 requires b=4. Since D+e/4≥404+60>480−p/16, q has no nonzero linear structure. The [lower bounds on c](upper712.md#lower-bounds-for-the-odd-comparison) give c≥94, strengthened to c≥96 by the [even congruence](differences712.md). In rank two c≥100 by the [three-direction bound](upper960.md). The ordinary comparison 3c≤1920−7D/2−p/4 at p=768 forces D≤408. At p=512 the two sign-product inequalities above exclude D≥412. Hence only 404 and 408 need be considered.

**The defect 404 is impossible. At D=408 the inactive weight b must be 4 or 8 in rank two and 6 or 8 in rank four. When b=8, at most two zeros occur on the even half. At b=4 in rank two, the positive sign-product bound gives 804c≤12(41216−84·408)=83328, so c=100 by the even congruence and the lower bound.** These are necessary conditions before any further exclusions.

To prove this, rank two and D=404 give c≤108 by the two sign-product inequalities and the even congruence. Hence the no-radical lemma applies. Use H=hat T/16 for the transform of the indicator T. The sign coefficients agree modulo 32 and w is a multiple of sixteen, giving integral H with H(0)=57 and ΣH²=7296. On the perpendicular to a nonzero direction the sum of squares is at most 7296−4·256=6272 when the lemma applies, by Parseval on the pairs. With S the inactive set of size b, the [square identity](upper952.md) gives at every frequency, including zero,

    H ≡ 3 hat(1_S)/4 + hat(1_J)/2 + hat(1_Z)   mod 4.

The candidate triples (b, |J|, |Z|) to exclude are (4,2,1) and (4,0,2) at D=404, then (10,1,1) and (8,0,3) at D=408. This suffices since b≤10 and six points cannot have affine Gram rank two.

In dimension d spanning the exceptional points set h to the displayed residue in {0,1,2,3}, ψ to 1,−1 on h=1,3 and zero elsewhere, and B to h(4−h). For a perpendicular test set both B and ψ to zero off the perpendicular. Write Q for the transform of ψ on d bits. Then H²+2ψH≥B, and replacing the bound at frequency zero by its exact value gains 3360. By inversion the relevant squared sum is at least

    3360 + 2^(11−d) Σ B − 2^(8−d)(Σ_{J} Q + Σ_{outside S,J,Z} max(Q,0)).

Here one uses T=1 on J and T=0 on S and Z. For (8,0,3) only the binary sum t of the three points of Z matters, as hat(1_Z)≡2+χ_t modulo four. Use the span of S and t, and allow every point outside S in the last sum.

Run `python3 check_edge920.py` for the [transcript](edge920_checks.txt). If S spans dimension m, the affine evaluations on it have dimension m+1 and pairing rank r=rank Ξ. Thus 2(m+1)≤b+r. Send an affine basis of S to zero and the unit vectors, try all choices of the remaining points and retain zero vector sum and the required Gram rank. For adjoining points use the [previous enumeration](check_upper712.py) in which each new point is in the current span or is the next basis vector. All lists fail the full squared-sum test except three at (4,0,2), each excluded by a perpendicular test.
