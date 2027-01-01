# Rank six excludes dependence of J on the indices alone

This works for **both** weights. Use [the normalization](allranks.md). Write b=1 at weight 1024 and b=0 at 1152. Put q=x₁x₂+x₃x₄+x₅x₆. Take indices a=(x,z) with T=q+z in the first case, and a=x with T=q+x₁+x₂ in the second. There are N=64·2^b indices and 5−b internal bits y. Write Aᵢ for the indices with T=i and n=|A₁|. Thus n=64 or 36 respectively. Probabilities use the whole eleven-space unless specified.

**Claim.** J is nonconstant on at least one internal cell.

Suppose otherwise. Since F+J is quadratic or lower, completing pairs by an affine change of the internal coordinates depending affinely on the indices gives

    F = Q(u) + L(a)·v + f(a),    y=(u,v).

Here Q is the sum of k paired products on 2k bits, L is affine of linear rank r, and f differs from J by a quadratic or lower function. Use j=64 Pr[J=1], h=64 Pr[T=0,F=1]. We have j≥8, h≥1 by [the six-coordinate bounds](allranks.md). Also j is integral by degree. On each six-bit section of J, the support spans the affine space and has xor zero. Hence at least three of its points lie outside any four-flat by [radical6.md](radical6.md). In units of 1/64 this holds for any codimension-two affine flat of indices. When b=1 either each slice of the flat is a four-flat or a whole slice misses the flat.

## The two budgets

Use P=(X−2(−1)^F)/8 mod 2 on A₁ and R=(Z−(−1)^T)/8 mod 2 on J=0. Write p,w for 64 times the whole-space proportions counted by these two bits on their specified sets. Define φ=T(−1)^F, ρ=E[(−1)^T Z] and Y=X(−1)^F. The [unshifted](allranks.md) and [shifted](ranktwo11.md) Parseval identities yield

    7(j+h)/4 + 7p/2 + 3w ≤ 68n/N + 7 − 1/8,                   (1)
    7(j+h)/4 + 3p + 3w ≤ 4E[φX] + 2ρ − 4n/N − 1 − 1/8.       (2)

Indeed 2ρ≤8. The costs on an active point are at least 224P in the first identity and 192P in the second. Each R costs 192. The subtracted 1/8 accounts for X(0)=0. The coordinate changes need not keep the origin fixed, since the charge is still at an inactive point with F=0.

Let nᵢ be the active counts in the fibers of L, t the active count of its zero fiber and m the inactive count of that fiber. If L misses zero use m=0 and omit the t terms. Then

    h ≥ (32/N)(N−n−2^(−k)m),
    4E[φX]+2ρ ≤ 8 + 2^(k+1) ∑√nᵢ − 2^(1−k−b)√t + t/2^(3+2k+2b).     (3)

For the second line use normalized Fourier coefficients. Each frequency of u contributes a factor 2^(−k), and a v frequency selects a fiber. For either fixed z frequency when b=1, unnormalized character sums over each fiber have mean square nᵢ on the 64 x frequencies because active points project injectively onto x. The same holds without z. This gives the sum of roots by Cauchy, using the bound 1/2 on the Fourier coefficients of X. On the 64 frequencies of the sign of T, specifically y frequency zero and z frequency one if present, replace the contribution for X by the maximum of 2|φ̂| and 1/8, using disjointness with Z. The bound max(2u,1/8)≤1/8+8u² gives the last two terms and the 8.

## Internal coefficients

All degree-four coefficients of X,Z in their integer multilinear expansions are divisible by eight and agree modulo sixteen, since X+Z=C. Higher coefficients vanish modulo sixteen. See [linear11.md](linear11.md). For R the internal coefficients of orders four, three and two are functions of a of degrees at most zero, one and two. They extend to all indices by dividing each nonconstant internal coefficient of Z by eight, possible since J is index-only.

For P use the same expansion of X, subtracting four times each pair in Q before division by eight for those pairs. These coefficients of orders four, three and two have the same respective leading parts as the preceding coefficients for R. Subtraction of twice the sign of F gives the following further contributions.

* In order four add the divided square of Q, the sum of products of distinct pairs.
* In order three add Q times L·v.
* When k=0, in order two add the products LᵢLⱼ.

This follows by expanding the product of 1−2M over monomials M of F modulo eight. The pairs in Q are disjoint from the variables in v. The bit f changes no listed contribution. The order-three vectors for P and R may differ by a constant in addition to the displayed term.

A nonzero fourth-order part costs at least 1/16 of a cell by minimum distance. With that part zero, a nonzero cubic part costs at least 1/8. By the Walsh bound a nonconstant affine scalar on the indices is nonzero on at least 14 or 16 active units, respectively. An affine vector of linear rank at least two is nonzero on at least 48 units of all indices. Units here are 1/64.

## Lower bounds used in the check

For **k=2**, either R has nonzero internal degree-four part, giving w≥(64−j)/16, or P has top u₁u₂u₃u₄ giving p≥n/(16·2^b). In this second case with r=1 necessarily b=0. If the cubic vector for R is ever nonzero then w≥(32−j)/8 as well. Otherwise P has a nonconstant cubic coefficient involving the fifth variable. At least 16 active cells therefore depend on that variable, costing at least 4/32 each. Indeed weight two would mean a line indicator, whose degree-four part fixes the line direction to be the fifth coordinate. Weights are even. Thus p≥(n+16)/16.

For **k=1,r≥1 or k=0,r≥2**, the two internal quartic parts agree. If nonzero charge both. Otherwise consider the cubic vector for R. If constant nonzero use w≥(64−j)/8. If it varies, w≥(32−j)/8. For k=0 the P vector then varies too, so charge p≥14/8 or 16/8. For k=1,r≥2 either the P vector varies and the same charge holds, or R has linear rank at least two and w≥(48−j)/8. If the R vector vanishes and k=1, the P vector has linear part Q times the linear part of L, giving p≥(n−max nᵢ)/(8·2^b).

For **k=0,r≥2** with R cubic vector zero, if the P cubic vector is constant nonzero, p≥n/(8·2^b), enough to use the bound below for the active alternative. Otherwise both bits are internally quadratic. Choose an r-space in the v coordinates on which the linear label map has independent components. Project the polar matrices by evaluating each on a uniformly chosen ordered independent pair in this r-space. Put D=(1−2^(−r))(1−2^(1−r)). At rank 2i of the restriction the chance of a nonzero evaluation is (1−4^(−i))/(2D), by counting nonradical first arguments. The cell weight fraction is at least (1−2^(−i))/2, hence at least 2D/3 times this chance.

For each independent pair, if the scalar R coefficient has genuine quadratic part in a, it is nonzero on at least 19−j units outside J. Indeed either it weighs at least 24 or its support is a codimension-two flat, missing at least three units of J. Otherwise the P coefficient has rank two in a, from the two independent components of L. Its active weight is at least 4 or 6 units respectively. For a rank-two scalar g, use

    |A₁ ∩ {g=1}| = (N−W_T(0)−W_g(0)+W_{T+g}(0))/4,

with |W_g(0)|≤N/2 and |W_{T+g}(0)|≤N/4. Thus the pair (p,w) dominates a convex combination of (2D/3) times (0,max(0,19−j)) and (4,0) or (6,0). For j≤12 the latter gives smaller or equal costs in both budgets, since 3·7≥(7/2)·6. For j≥13 at weight 1152, 3·6≥3(19−j) and (7/2)·6≥3(19−j), so take the former. At weight 1024, j≥13 already fails for the applicable k=0,r≥2 by the h bound. This justifies using the two endpoints.

The other k,r use only (1)–(3). The [script](check_index6.py) enumerates row spaces of L in echelon form and checks their Gaussian binomial counts. It counts active points per fiber, allowing each choice of zero fiber and also no such fiber when the codomain is larger than the image dimension. It uses rational upper approximations to square roots on collecting like terms, and tries all j from 8 through 25 by (1). These are the only remaining rows.

| b | k | r | t | j |
|---:|---:|---:|---:|---|
| 1 | 1 | 0 | 64 | 8 through 11 |
| 1 | 1 | 1 | 28 | 8 |
| 0 | 2 | 0 | 36 | 8 through 10 |

## Finishing the three rows

In the first row h=8+m₀/4 where m₀ is the weight of f(x,q(x)). This graph restriction has degree four. Its top is the divided square of q plus q times a quadratic from the z coefficient of f. The three coefficients on products of distinct whole pairs have odd sum, since a whole pair in the correction contributes twice. Thus m₀≥4. Inequalities (2)–(3) give 7(j+h)/4+1/8≤33.5, excluding j≥11.

For j≤10, J is independent of z. Indeed the two six-bit sections differ by a quadratic or lower function. If different their total weight is at least 22, since either the difference has weight at least 24 or it is a four-flat and both sections have at least three ones outside. Thus m₀≥8 by the six-bit bound, and f on A₁ differs as a function of x from f on A₀ by an affine term. The inequality leaves m₀≤12. In (3) the contribution from the z frequency zero can now use the actual absolute sum of the normalized sign transform of the graph restriction. By isolating the coefficient of magnitude d=64−2m₀ in its unnormalized transform, this sum is at most

    l = (d + √(63(4096−d²)))/64.

This decreases 33.5 by 2(8−l), contradicting the lower bound 7(16+m₀/4)/4+1/8 for all m₀=8,…,12.

For the last two rows use 324−X²≥192P+4(18−Y) on A₁. At the t active cells with L=0, the mean of 18−Y is at least 18·2^(−k)−|E_y X| in each cell, by the triangle inequality after multiplying by the sign of F. If l of the 64 frequencies of the sign of T are used by X, the loss 8−2ρ is at least l/8. The sum of |E_y X| over the t cells is at most 4√(lt) from those frequencies, with at most another 32√t from z frequency zero when b=1. This is Cauchy on the 64 x frequencies using the distinct projected x coordinates. Thus in (1) replace (7/2)p by

    3p + (4/N)(18·2^(−k)t − b·32√t − 2^(1−b)t).

Here the last term results from minimizing l/8−(16/N)√(lt).

* In the second row h≥11.5 and p≥28/16 when the R vector of order three and the internal quartic vanish. The other coefficient cases already fail (1), by the bounds above. The new left side is at least 7(8+11.5)/4+3·28/16+(8·28−32√28)/32 > 41−1/8.
* In the last row h≥10.75. Indeed f has odd weight on A₀ by the full coefficient of (1+T)f, improving 10.5 by 1/4. Here 3(p+w)≥3·36/16 in either quartic case. The new left side is at least 7(8+10.75)/4+3·36/16+90/16 = 45.1875, exceeding 45.25−1/8 by **1/16**.

This proves the claim.
