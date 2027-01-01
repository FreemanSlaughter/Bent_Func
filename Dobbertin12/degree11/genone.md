# Elimination of the remaining constant-one radical differences

Assume T is biased and the differences of F and J in the radical direction are respectively one and zero, as in [the constant-one proof](tenone.md). We exclude **every remaining weight w≥536**. Together with the three lowest weights this completes this branch.

## Moment constraints

Write n=t/2, B=J on the ten-bit core, b=wt B=w/2 and r=(−1)^T. Write Q for the polar of T. After charging 112(w+1024−n)+256 and the active X parity cost 224·66 as in that proof, the allowance for the correlation loss and the excess Z defects is

    248n−66240−112w.

This forces n=528. The allowance is now 64704−112w, hence w≤576. Here w is divisible by eight by ten-bit quartic divisibility. The difference (Z₁−Z₀)/8 modulo two vanishes. Otherwise it is cubic or lower of weight at least 128 and has at least (128+232−b)/2 ones outside B, costing 192 each, already too much.

Use the signs s and multiplicities δ of the constant-one proof, so s is the dual of r and δ(a) is 0,1 or 2 at each frequency. Let e=Σδ and m be the number of multiplicities equal to one. Put

    S(x)=r(x) Σₐ δ(a)s(a)(−1)^(a·x).

Then |S|≤e and 64e is the correlation charge. The inversion identity states that for Gᵢ=(17−rZᵢ)/4,

    G₀+G₁ = 1/2 + S/4.

Since Gᵢ ranges from 0 to 8, has parity B, and G₀≡G₁ modulo four, S is at least −2 and is −2+8B modulo sixteen. Thus e is even. The first and second moments give

    Σ S = 32e,     Σ S² = 1024(2e−m).

The m frequencies of odd multiplicity affinely span the ten-space and m≥12. Indeed rS≡−2r modulo eight. Comparing integer multilinear coefficients of orders one and two shows, over the binary field, that these frequency columns sum to zero and the sum of their outer products is Q. They therefore span linearly. They cannot lie in an affine hyperplane with constant term one either, since its normal would be annihilated by Q. Finally their number is even.

## A degree-eight constraint

Let E=(S+2−8B)/16 modulo two and identify it with its support. Each point of E except those with S=54 costs at least 128 excess Z defect. Indeed if neither Z value spends any excess, both G values are in {0,8} off B or {1,7} on B. Their congruence modulo four leaves only S=−2,30,62 off B and S=6,54 on B. Of these only S=54 belongs to E.

In paired coordinates, E has degree eight with top the sum of the five products of four whole pairs. To see this, write

    rS ≡ −2r + 8rB + 16E   modulo 32.

The integer coefficients of rS of orders at least five vanish modulo 32 by the character expansion. Those of −2r vanish at orders above six, by expanding the sign of a quadratic. In 8rB=8B−16TB the last product has degree at most six modulo two. In the integer lift of B modulo four, the degree-eight terms arise from −2 times products of two disjoint quartic monomials. The fourth part of B consists of products of any two whole pairs. Thus each choice of four whole pairs occurs three times, and there is no higher contribution.

Consequently the binary sum of the outer products of the points of E is Q⁻¹ by the full-degree coefficient rule, first in paired coordinates and then by a linear change. Also |E| is even and its points sum to zero. The preceding affine span argument gives |E|≥12.

If |E|=12, an affine change puts E at zero, the ten coordinate vectors and their sum. Indeed take an affine basis and use the zero sum. Now Q⁻¹ is the matrix with ones off the diagonal and zeros on it, its own inverse. Put

    D_E(a) = s(a) Σ_{x in E} r(x)(−1)^(a·x).

Affine terms in T only permute this table, so use T=σ₂. For a of weight j the value is (−1)^floor(j/2) times 1+10−2j−(−1)^j, by the quadratic transform or direct summation. Thus D_E equals ten at twelve positions and at most two elsewhere. There are (e−m)/2 double multiplicities. Therefore

    Σ_{x in E} S(x) = ΣδD_E ≤ 2e + 8(12+(e−m)/2).                 (1)

## An isotropic subspace

For x in the ten-space let c(x) be the binary vector of length e, with repetitions according to δ, whose entries are the sign bits of r(x)s(a)(−1)^(a·x). Its weight is (e−S(x))/2. This map is injective by the affine span of the odd frequencies. In particular **at most one point has S=e**.

Take H={x:S(x)≥p} with 3p>2e+2. For any three points x,y,z in H, c(x)+c(y)+c(z) equals c(x+y+z) up to a possible complement. A complement is impossible. The left side weighs at most 3(e−p)/2, while a complement weighs at least (e−2)/2 by S≥−2. Hence T(x)+T(y)+T(z)+T(x+y+z)=0. Fixing z in H, all differences x+z therefore span a totally isotropic space for Q. Thus |H|≤32 and H lies in a translate of a maximal isotropic five-space L.

First take p=54, valid since 64e≤4672 implies e≤73. At least ten points of E lie outside this translate. Indeed project the translated E to the quotient by L. Its five coordinate rows are linearly independent since E affinely spans the ten-space. Their Gram matrix vanishes since the outer-product sum is Q⁻¹ and the annihilator of L is totally isotropic for Q⁻¹. Thus the five rows give a self-orthogonal space on the columns outside the translate, requiring at least ten such columns. All those points cost at least 128. As 64·54+128·10>4672, we have e<54. Hence all of E costs at least 128 per point, so 64e+128·12≤64704−112w and e≤49.

Next take p=30 whenever e≤42.

Each coordinate of c is affine on the corresponding translate of L. At least ten vary there. Indeed take the five independent directions of a basis of L and their five corresponding differences of c. These difference vectors are independent by affine span of the odd frequencies. Their binary Gram matrix vanishes. The constant contributions vanish in the products since e is even and the frequency columns sum to zero, and the remaining products are pairings under Q. Thus on the varying coordinates they span a self-orthogonal space of dimension five, requiring at least ten coordinates. Each varying coordinate is one at sixteen of the 32 points, hence

    Σ_{x in H} wt c(x) ≥ 10(|H|−16).                              (2)

## Integer check

Above the baselines −2 and 6 the only possible values of S are 14,22,30,38,46. Their extra Z charges are at least 256,128,0,128,256 respectively by checking G₀,G₁. All but 30 belong to E.

The [integer check](check_genone.py) distributes the first-moment increment 2e+128−b/2 in units of sixteen among these values, imposing the charges, the second moment and |E|≥12. At weights 544 through 576 no records pass. At 536 there are 55. Inequality (1) excludes 24. Injectivity excludes 18 more. All 13 remaining records have e≤42. Eleven give |H|>32. The last two have e=40, m=34 and give 29 or 28 values of 30 and three of 38 on H. Both violate (2).
