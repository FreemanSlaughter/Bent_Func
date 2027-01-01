# A seven-flat with all four labels and constant M on each fiber

Use the [switching notation](switch532.md). Suppose d>0 and H has weight 128 and projects onto all four labels. By equality in the cubic minimum, its support is an affine seven-flat. Its four fibers are parallel five-flats in y, with common three-dimensional normal space Λ. We treat v in Λ here.

## Just one affected section

Write o for the minimum number of points outside A in a coset of the direction of those five-flats. The [checker](check_full532.cpp) verifies o≥16 over all 97155 normal spaces and their eight cosets. On each label with L=0, at every position of H outside A, one of the two V bits contributes to W. In particular W≥3o.

On M=0 each label cuts out a seven-flat. The restriction of H to it is either zero or a five-flat indicator, with the same rank-two polar whenever nonzero. Since v belongs to Λ, M on the support of H is L plus an affine function of the label. Thus the intersection is nonempty at one or three labels. As D+H is quadratic, the four polars of D on these seven-flats are three copies of a polar and one copy differing from it by the specified rank-two form.

On any label where the restriction of D is nonzero its weight is at least 32. Write cᵢ for the weight of K at R=0 in each label. Each cᵢ≥10 by the [eight-variable moment bound](../spectral/zero.md) on the product of K with the R=0 indicator. Its sixth part is the third divided power of the nonsingular polar. Use the cost

    224(c−j) + 32(I−j) + 192d + 192(W−1) + Δ ≤ 29632−3072h,
    h=(t−480)/32.

For d≥128 the two terms from d,W alone exceed the budget. For 96≤d<128 some label is untouched, giving c−j≥10 and a cost at least 29696. Hence the repeated polar is zero. All three corresponding restrictions vanish, as a nonzero affine restriction would add 64 to the minimum 32 on the last label. On the last, exceptional label D has rank two and weight 32 or 64.

## Enumeration

Permute the labels to put the exceptional label last and a smallest ordinary cᵢ first. Write K=A+H+P, with P quadratic or lower. The checker uses permutations of the first nine positions in the [even-subset model](switch532.md), preserving A and Q exactly. This reduces the common y polar of P to 2038 orbits. Generate them as in the [graph enumeration](check_cells532.cpp) with only the first nine positions allowed. For each polar take all 512 affine corrections. The weight on the relevant Q level of A+P in the first label need only be at most 45. Indeed the smallest ordinary cᵢ is at most

    floor((29632−6144−192(3o−1))/672) ≤ 21,

and any five-flat has at most 24 points on either Q level by restriction of its polar. List the three-dimensional normal spaces by choosing the smallest nonzero mask, then the smallest outside its span, then the smallest outside the resulting plane. For each choice try all eight first cosets, both levels and all the listed corrections at the displayed cutoff for cᵢ.

For the next two labels the cosets and affine corrections are unrestricted apart from the budget and ordering with respect to the first label. In the last label the coset, the y slope of P and the value of α are forced by vanishing binary sums over the four labels. Both constants of P are allowed. We bound W from below by the sum of the three smallest outside counts in the chosen cosets, allowing the original L=1 label to be any of the four.

For each of the seven nonzero v in Λ the value of M on H is constant on the ordinary labels and opposite on the last, giving two choices. In evaluating Δ we may put L=1 on the last label only, as this changes the sign by a character. For D on the exceptional seven-flat begin with any Λ coset contained in that seven-flat and add an arbitrary affine restriction. The y slopes are taken modulo v. Keep the exact charges including I,j, the actual n, and Δ.

## Recovering the difference test

For the remaining odd test take any direction b in y with v·b=1. On M=1 the value

    H(e,y)+H(e,y+b)+D(e,y+b)

equals D(e,y) up to an affine word, since the difference of the quadratic D+H is affine. All the displayed values are known. On M=1,q=1 we have R=0, so the sign exponent F₀ equals K+1+D. We can drop any affine term, since it only translates or negates the transform of the signed mask. This argument uses the same b on all four labels. The [integer mask procedure](dswitch.md) supplies a strict bound for each remaining comparison.

There are 30160 first-label choices and 97240 four-label tuples before choosing v. Of 24410 comparisons reaching Δ, 254 require the difference test. None passes.
