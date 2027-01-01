# Ten labels at u=512 in the biased varying case

In degree eleven at rank ten, w=544 with the varying radical model is incompatible with **wt(q+M)=512 and wt M=384** for both biased parities. Together with the [six-label argument](labels_next.md), this excludes u=512 whenever M uses only the four label bits.

## Setup and costs

Use the [same notation and lift](labels_next.md) with M=L. In particular

    A=[wt y=0,5,6],   Q=⌈wt y/2⌉ mod 2,   L=[wt e=0,3,4],
    R=q+M=Q+α,   B=A+LQ+δ,   J=B+zL,   K=F₀+M+D+LR.

Here α is nonconstant affine. By permuting the circuit of six labels L=1, take α=e₁ at n=wt q=496 and α=1+e₁ at n=528. We allow δ to indicate any one of the six circuit labels, since the original label 1111 may move. In this normalization α takes value one on four or six of the ten labels outside the circuit respectively.

The [lift calculation](switch544.md) with ℓ=0 gives H cubic or lower and D+H+δ+Lα, K+A+H, F₀+B quadratic or lower. In integer notation use

    Z*=(−1)^α (2⌈wt y/2⌉−3−2(−1)^z(L−2δ)),
    V=(Z−Z*)/8,    H=V₀+V₁,    D=(X₁−X₀−4M)/8

with quotients reduced modulo two. Set k=wt(F₀ on q=M=0), p=wt(K on q=M=1), d=wt(D on M=0), i=wt(DF₀ on q=M=0), W=wt(V on J=0). For U=q(1−M)(−1)^F₀ put Δ=64 |supp U|−4 Σ(|hat U|−16)₊ with unnormalized transforms. As before,

    224(k+p)+192(d−i)+192W+Δ ≤ C,   Δ≥0,

where C=152n+63232−112·544−16·384−96·512 is 22400 or 27264. On each of the ten labels outside the circuit Wₑ is at least the weight of Hₑ outside A, hence at least half the weight of Hₑ.

Use the [six-bit table](labels_next.md) for A+g plus affine corrections on Q=0,1. For k, g is the common quadratic part in y after removing A, since L=0 there. We get k≥34 or 38 respectively. Each p contribution is odd, and p≥14 or 10 when H has no pure y cubic.

## The pure cubic

A nonzero pure y cubic of H is shared by D, giving W≥40 and d≥80. Since i≤k we have the floor

    192(d+W)+32k+224p.

It excludes n=496, and n=528 if W≥50. Otherwise some Hₑ has weight four outside A, so is an affine three-flat indicator of weight eight. Its flat is spanned by four points of A. As in the six-label argument there are two representatives under the seven coordinate permutations on (y,parity y), and the same table with this indicator added to A gives p≥10.

Every Dₑ of weight eight has the same flat direction as this Hₑ. Indeed the top part of an affine three-flat indicator is the product of the three independent normal forms in the exterior algebra, determining their span. For either representative the [checker](check_labels_ten.cpp) verifies that each parallel flat meets either Q level in at most six points.

We claim d−80+k−i≥4. On any of the ten labels a D weight above eight contributes at least one, as does kₑ>iₑ. In type (1,7) the six labels with α=1 have kₑ≥7. Outside types (1,7),(5,3) the four labels with α=0 have kₑ≥7. In type (5,3) these four labels each have kₑ=5 or kₑ≥11. For the former, the checker verifies for all 112 quadratic parts and both directions that the five points of the unique minimizing correction on Q=0 do not all lie on a parallel flat. This proves the claim.

The charge is now at least 192·124+32·38+224·10=27264. Equality would require k=38 and Δ=0. This k requires the unique minimizing corrections of type (5,3), depending only on α. In the opposite levels defining U the number of negative signs is four times one odd weight plus six times another, hence two modulo four. Since |supp U|=328, hat U at zero is four modulo eight. The inequality (|x|−16)₊≤x²/64 used for Δ is strict there, a contradiction.

## Quadratic and affine sections

The y polars of D and H are now affine in e, differing by a constant. A constant nonzero one gives d≥160 or W≥110, impossible using k+p≥48 in the latter case. If they vary, at least four of the ten labels have nonzero polar for each. Hence W≥44 by the quadratic weight and circuit intersection argument of the six-label proof, and d≥64. This excludes n=496 by the floor. At n=528 if five or more D polars are nonzero then d≥80. The floor reaches 27264, and equality would need d=80 and i=k. Then only five labels have any D ones, contradicting the positive k contribution of every label. If exactly four are nonzero, the other six k contributions total at least 18 since there are only four α zeros. Charge their full 224 each instead of 32 per point. This gives at least 192·108+32·38+224·10+192·18=27648.

We are left with affine sections of D,H. All counted words use the same g up to multiples of Q, so k+p≥64. If D is nonzero on h of the ten labels it contributes at least 32 per such label. For the remaining k contributions and all of p use the minima from a dominated pair (1,7) or (5,3), giving at least 64−7h. Thus

    192·32h+224(64−7h)+192W ≤ C.

This gives h≤2. At h=2 even one nonzero H section outside L would cost W≥24. With H zero there the y slope of D is affine there since D+H+δ+Lα is quadratic or lower. A nonzero affine bit takes value one at least four times on those ten labels, impossible. Two constant-one D sections would cost d=128, also impossible. At h=1 we have d+W≥56 since either d=64 or the single nonconstant D section again needs H nonzero on one of the ten labels.

## Enumerating the slopes

For h=1 let k* be the contribution of the exceptional label. Use the lower cost

    192·56 + 224(k+p−k*) + 32k* + Δ.

This already excludes n=496 and every pair of minima with sum at least 14. For the latter the unaffected count is at least 8(μ₀+μ₁)−18≥94, since each minimum is at most half the corresponding level size. In type (5,3), among the nine ordinary k labels at most two can miss their minimizing slopes since each miss costs at least 224·6. The F₀ slope is affine on the ten labels, as is the preferred slope. A discrepancy therefore vanishes everywhere. In type (1,7) at most one of the four α=0 labels of L=0 can miss its preferred slope. Indeed two ordinary misses would cost 224·28 extra, and if the exceptional label has α=0 the other fifteen minima total 63, leaving less than 224·14. Those four labels 1,3,5,9 affinely span the α=0 hyperplane. Try the possible changed slope, and an arbitrary extension to α=1. The checker allows independent constants on the ten labels and uses the minimum p for g. The 8640 comparisons give minimum cost 32752.

For h=0, on M=0 we have K=F₀. Each y slope bit of D is quadratic or lower in e, vanishes on L=0, and hence is a multiple of L. Thus

    Kₑ=A+g+λ(e)·y+cₑ

with λ affine plus L times a constant vector, and cₑ of degree at most three. Keep 224(k+p)≤C. The only possible minimum pairs are (1,7), (5,3), (7,7), (9,5), verified by scanning g.

* For (5,3), at most nine slopes differ from the preferred affine map, since each miss adds at least six. Two independent scalar components of the discrepancy would have combined support at least ten. Indeed the three nonzero combinations have weights at least six and one is affine of weight at least eight, with their sum twice the support size. Thus take one arbitrary scalar affine bit plus an optional L, times any constant vector.
* For the other pairs choose α=0 except for (9,5), where we choose α=1. On that hyperplane the preferred slope is unique and at most four slopes can differ from it. For (1,7) each miss costs at least fourteen. For the others the minimum total is 112 and each miss costs at least two, with even total at most 120. For each discrepancy support of size up to four, list the 32 scalar functions affine plus optional L on that hyperplane and take a basis for those supported in the chosen set. The checker confirms dimension at most two. Assign the vector coefficients arbitrarily, keeping the specified support. Extension to the parallel hyperplane is determined up to a constant vector since L is nonaffine on each hyperplane.

Try all constants within the budget and compute Δ on all records. For n=496 the 3968 comparisons give minimum charge 22880. For n=528 the 422080 comparisons give minimum 23344 and leave 256 records. Even parity of the constants cₑ leaves **128**. In all of them k+p=64 and the affine corrections depend only on α.

## Determining the next binary digit

We now have W≤20. On L=0 this forces H=0 since a nonzero affine section costs at least 24. Since the slope map of K is affine, that of D is affine, and it vanishes on L=0. Hence D depends only on e. Also K+A is quadratic or lower since its corrections depend only on α. Now H is quadratic or lower, so H=0 or L by its support. Similarly

    D=δ+Lα+bL,   b in {0,1}.

Write H=jL. The quartic or lower word V+jJ ignores z and has the same W as V. If its pure y fourth part were nonzero then each circuit label would contribute at least four by the quartic minimum, too much. Otherwise its sections are cubic or lower, so on each of the other ten labels twice its weight outside A is at least its full weight. Thus W bounds its total weight on the core, which if nonzero is at least 64. This proves V=jJ.

Define

    Xᵇ=2q+4(−1)^q F₀,     π=(X₀−Xᵇ)/8 modulo two,
    T₀=(1+q)M F₀ K,       E={R=0, K=1}.

Here |E|=64. The pair costs give at most 20 differences between π and T₀ outside E. Indeed on M=0,q=1 the two active parity bits equal π and each costs 192 beyond the full even test by the [active inequality](aff528.md). On M=0,q=0,F₀=0 they again cost 192 each. On M=1,q=1,K=0 the two active parities agree and each costs at least 224 if nonzero. On M=1,q=0 the inactive entry with F=0 has parity π+F₀K after division by eight, costing 192 when odd. These charges are additional to the 23344 floor. As usual the reserved zero of X has no such odd parity.

Take the integer multilinear coefficients of Xᵇ+Z*₀ in orders at least four, divide by eight and reduce modulo two. Write P for the resulting binary polynomial. Division is exact by the [Walsh divisibilities](linear11.md), also checked directly. Since X₀+Z₀ has coefficients divisible by sixteen in these orders,

    P+π+jB is cubic or lower.

For each record, both b and all six positions of δ, the checker constructs π* agreeing with T₀ outside E such that P+π* is cubic or lower. Start on each label separately, trying all assignments on E there, at most seven bits. Verify the combined solution on the full ten bits. All **1536 checks** succeed.

If j=1, π+π* differs from B by a cubic, so has weight at least 16·8 by the six-bit bound. If j=0 any nonzero difference has weight at least 128 by the cubic minimum. But at most 64+20 differences are possible. Therefore V=0 and π=π*.

## Sparse lifts

Choose X*₀,X*₁ as the centered residues in [−8,7] of Xᵇ+8π* and Xᵇ+8π*+4M+8D modulo sixteen. Their absolute values are at most six. The checker verifies that both the sum and difference transforms are multiples of 1024, with absolute sums 10240 and 6144. Thus X* has half-integral normalized Fourier coefficients with absolute sum eight. Those of Z* are half-integral with absolute sum seven from its displayed expression.

As in the [balanced sparse lift argument](close544.md), X−X* and Z−Z* are multiples of sixteen below 32 in absolute value. The total mean squared difference is at least 512−15/2 by Parseval and the normalized coefficient bound 1/2 on X and Z. Hence at most 60 of the 4096 differences are zero. But the indicator 1+(X−X*)/16 modulo two has degree at most five by the half-integral expansions. It is nonzero since X has a zero, so its weight is at least 64. This contradiction proves the claim.

Compile the checker with GNU C++17 and optimization alongside channel532.hpp. It uses the inherited six-bit facts verified in check_labels_next.cpp.
