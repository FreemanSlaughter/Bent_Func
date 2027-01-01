# A factor times a nonsingular eight-bit quadratic is impossible

In the rank-two case the nine-variable cubic part shared by the four cells cannot have the form

    t C,    C=u₁u₂+u₃u₄+u₅u₆+u₇u₈

in independent internal coordinates. This is class 32 in the zero-based nine-bit list in [orbits.txt](orbits.txt). Its four masks 140,146,161,448 have common bit 7, and the residual pairs partition the other eight bits. The exclusion uses [the no-factor theorem for J](nofactor.md), but it does not require a bound on wt(J) beyond that theorem.

Fix the index x,y and also t. On the resulting eight-bit sections F and J are quadratic or lower. For either bit, the two polar forms obtained with t=0,1 sum to C. Thus their half-ranks add to at least four. As in [the cell calculation](quadraticcells.md), write P,R for the next parities of X,Z, respectively. On any of the eight sections their quartic parts are

    P⁽⁴⁾ = A + B^[2],        R⁽⁴⁾ = A + L^[2],

where B,L are the polar forms of F,J there and A is a common four-form. Indeed A is given by the order-four coefficients of X/8 or Z/8 modulo two. These coincide and are independent of the three fixed bits. The notation B^[2] denotes the divided square.

Measure costs by summing the unshifted defects 256+68T−X² and 256−(Z−r)² and dividing by 16. By [the Parseval estimate](upper11.md) the available total is at most 6656.

## Three active pairs

For each of the three active index values T=1 the two P sections differ by a polynomial with quartic part

    Δ = C^[2] + C∧B.

This four-form has no linear factor. Indeed on an arbitrary linear hyperplane C restricts to rank six, so use its three paired products p₁,p₂,p₃ in adapted coordinates. In the restricted Δ the three coefficients of pᵢpⱼ are 1+bᵢ+bⱼ, where bᵢ is the coefficient of pᵢ in the restricted B. Their sum is one. Thus Δ restricts nontrivially on every hyperplane.

By the Kasami–Tokura classification cited in [zero.md](../spectral/zero.md), an eight-bit Boolean polynomial of degree four and positive weight below 30 has at least one linear factor in its top form. Indeed the possible weights are 16,24,28 and the two-product normal form in each case has at least one common factor, as does the quadratic-times-two-factors form. Hence each pair of P sections has combined weight at least 30. Each one costs at least 224/16=14. This gives at least 1260.

## The remaining five pairs

The same cost argument now applies to J with R on all four index values and to F with P on the single inactive index value. Each one of the quadratic bit costs at least seven. Each one of its next parity outside the support of the bit costs at least twelve. The origin contributes sixteen more to the inactive even cost, since X=F=P=0 there.

For an eight-bit quadratic of half-rank 0,1,2,3,4 the minimum weights are 0,64,96,112,120. If A=0, every half-rank-three section also has at least four ones of its next parity outside its support, and every half-rank-four section at least ten. In fact the product of the parity with the complement of the quadratic has degree-six part the sum of all products of three distinct paired monomials. The first bound follows from minimum distance and the second from [the eight-dimensional Gram bound](../spectral/zero.md).

If A is nonzero, a half-rank-zero section costs at least 192. Either the bit vanishes, in which case the next parity has at least sixteen ones, or the affine bit has weight at least 128. Summing the section bounds gives the following costs per pair.

| Case | Half-ranks 0 and 4 | Both half-ranks positive |
|---|---:|---:|
| A nonzero | 1032 | 1232 |
| A zero | 960 | 1280 |

In the bottom right entry use the ranks 1,3 or 2,2, or larger. In particular 7(64+112)+12·4=1280.

The polar matrix of J varies affinely with the three fixed bits. Its zero set is empty or an affine flat, so the number of J pairs of type 0,4 is 0,1,2 or 4. In the last case the four zero-matrix sections form a hyperplane in the full eleven-space after including all internal bits. At least one of those sections has a nonzero affine J by the no-factor theorem. This adds at least 896−192=704 to the first row estimates or 896 to the second. Consequently the four J pairs together cost at least 4528 if A is nonzero, and at least 4480 if A is zero.

Including the inactive even pair and the origin, the total cost is at least

    1260 + 4528 + 1032 + 16 = 6836     if A is nonzero,
    1260 + 4480 + 960  + 16 = 6716     if A is zero.

Both exceed 6656. This proves the exclusion.
