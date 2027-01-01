# Constant matrices in balanced rank four

Use the notation of [the matrix restriction](notes2.md). Assume d=0 and put B_J,B_F for the constant alternating forms on the internal bits. Recall from [the index exclusion](index.md) that J depends on at least one internal bit.

## Both matrices zero

Write L(a),M(a) for the vectors of internal linear coefficients in J,F respectively. They are quadratic and differ by an affine vector function of a. Write h for the dimension of the span of the values of M. The quadratic parts of its scalar components span a space of dimension r≤h. Then F uses at most h bits in (1). Each nonzero L position costs 1/2, and likewise M on A₀, so s is a multiple of 1/2.

A nonzero affine scalar component of M is nonzero on at least six points of A₀. A rank-two component is nonzero there at least twice, and the matching component of L has weight at least eight. The count is even, since the restriction to the graph is at most cubic on four bits. A rank-four component costs at least twelve L positions plus two M positions, except for M=T which may have no M positions. Indeed only 0,T vanish on A₀ among quadratics, as seen by substituting z=x₁x₂+x₃x₄. A nonzero linear coefficient multiplying z produces a nonzero cubic term since multiplication of a linear form by this nondegenerate quadratic is injective in degree three.

For h=r>0, take h independent components of M and their corresponding L components. Sum the preceding estimates over the 2^h−1 nonzero combinations, dividing by 2^h since every active position is counted 2^(h−1) times and costs 1/2. Thus

    s ≥ 10(1−2^(−h)).

For h=1,2,3,4 this contradicts (1) after rounding up to multiples of 1/2. For h≥5 there must be some rank-four combination. Otherwise the polar forms are decomposable and any two intersect in a linear factor. Such a space has dimension at most four. Indeed if two generators are uv and uw then any further generator without factor u must be supported on the three-space of u,v,w by intersecting both. Once such a generator occurs even the others with factor u must lie there. If every generator has factor u then there are at most four independent ones. A nonzero order-four Pfaffian has at least 2^(h−2) ones on the parameter space, giving at least that many rank-four combinations. This improves the lower bound by 1−2/2^h (allowing one exception M=T), which makes s>10.5.

For r=0, L is affine and nonzero, giving s≥8. If h>0 then s≥8+6/2, impossible, while h=0 violates (1). For j=h−r≥1 and r≥1, the j independent scalar affine components of M cut out a common zero set in A₀ of size at most 10,6,4,2,1,0 for j=1,…,6 respectively by the intersections used previously and the size of a flat. Also L has at least 16(1−2^(−r)) nonzero positions by summing the weights over r independent quadratic parts. For j≥2,r≥2 we get s≥6+5=11. For r=1 the same estimates give at least 7,9,10,11 respectively for j=1,2,3,≥4, contradicting (1) or s≤10.5. For j=1 and r=2,3 we get s≥9,10 which contradicts (1), and r≥5 gives s>10.5.

The only remaining pair j=1,r=4 requires equality s=10.5. Thus L has exactly fifteen nonzero positions, all fifteen scalar combinations of the chosen four quadratic components having weight eight and rank two. By the preceding classification they have a common linear factor α in top degree. All their supports lie in the same affine hyperplane with normal α. In fact two supports in opposite hyperplanes would have sum of weight sixteen. Outside this common hyperplane J must vanish by equality in the weight count, so its quartic term is divisible by α. Hence α is independent of z.

The affine component λ of M is nonzero on exactly six points of A₀, hence involves z. On λ=0 all other M components must vanish on the ten points of A₀ there. The restriction of T to λ=0 is rank four, and on this four-space the only quadratics vanishing at those ten points are 0,T. Indeed the count of ones of such a quadratic R on T=0 is 5−(W_R(0)+W_{R+T}(0))/4. Unless R=0 or T, both Walsh values are at most eight (a constant one has a negative Walsh value at zero). A rank-two component must therefore vanish on the whole hyperplane. All four polar forms are then divisible by the linear part of λ, impossible since α is their unique common linear factor.

## A parity estimate on active flats

Let an affine flat of indices inside A₁ be such that F is quadratic on the union of the corresponding full cells. Suppose a translation t of indices takes those cells to cells where J vanishes identically. If the rank of F on the flat with internal coordinates included is at least four, the original Parseval count incurs an extra cost of at least 192 per point on at least 1/16 of that flat, in addition to (7/2)s+1/8 in the averaged inequality. Indeed the translation of Z and common character normalization of [weight768.md](weight768.md) give X',Z',F' with T=1, J'=0 on the flat, preserving all costs after permuting those for Z. The two parity bits

    P=(X'−2(−1)^F')/8 mod 2,     R=(Z'+1)/8 mod 2

have sum (X'+Z'−1+4F')/8 modulo two. This has degree four with leading form the divided square of F' by integer coefficient divisibility and the quadratic lift. In detail, X'+Z' is a half Walsh spectrum so its coefficients of order four and higher are divisible by sixteen. Those in 4F' at these orders modulo sixteen are eight times the divided square on degree four, zero above it. The polar rank is unchanged because F' differs by an affine term there. The divided square is nonzero in rank at least four. Minimum distance applies and each position with P or R nonzero costs at least 192 extra since |X'| is then 6 or 10 or |Z'+1| is eight. This also applies simultaneously to disjoint flats with the same translation. With at least one identically zero J cell anywhere, it applies in expectation to every single cell of rank at least four, translating uniformly and counting only hits on zero cells.

## At least one positive rank

If the J rank is positive it must be two since rank four costs twelve. Now F must have rank zero since even rank two adds four. Let h be the dimension of the span of the values of its internal coefficient vector M. We need h≥4 by (1). Outside the two-dimensional image of the J matrix any nonzero J coefficient costs at least two extra. That is impossible since M is nonzero on at least two points of A₀ (only 0,T vanish there), costing at least one. Hence M is affine outside that image, also impossible since a nonzero such coefficient adds at least three to s.

Suppose then only F has positive rank. Write l for the dimension of the value span of L, the internal coefficient vector of J. It is positive by [the index exclusion](index.md). The J charge is at least 8(1−2^(−l)) by summing component weights. Rank six in F is impossible since it adds seven. For rank four, s≥10 and J has at least 22 identically zero cells since any nonzero one costs at least half. Applying the parity estimate in expectation to the sixteen active cells gives

    37 ≥ (7/2)·10 + 1/8 + 16·(22/32)·4·192/2048 > 37.

For rank two, l≤2. Outside the joint span of the F matrix image and the values of L, all F coefficients are affine. If l=2, then s≥10 so no such coefficient can occur (one costs at least 6/4). Thus k≤4 in (1), impossible. If l=1, then s≥8. For j=0,1 independent affine coefficients beyond the joint span, we have k≤3+j and s≥8+1.5j, again impossible by (1). For j≥2 at least ten positions in A₀ have a nonzero such coefficient. Thus s≥10.5, forcing equality. J has at least 24 identically zero cells, so for any two cells of A₁ there is a translation taking both to zero cells. Some pair differs in a coefficient outside the joint span, since two independent affine functions cannot be constant on the spanning set A₁. On this pair of cells F is quadratic of rank at least four, from the internal rank-two form and the extra cross term outside its image. The parity estimate costs at least 8·192/2048=3/4, impossible since 37−(7/2)·10.5−1/8=1/8.

This eliminates d=0.
