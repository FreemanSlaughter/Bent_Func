# Full variation at 1024 with only the graph label nonlinear on a class

Use the [five-bit classes](detthree1024.md) and the [balanced prices](balvar8.md). Suppose the restricted index polar Q has rank two, the two free-label polars P,R vanish and the graph-label polar S has type 10 or 11. **Both possibilities are excluded.** This argument uses integer upper and lower bounds from shared slopes, cubic parts and the two paired discrepancy words. It applies separately to each of the two indicated rows of [the original list](open1024.csv).

## Coordinates

Use class bits b,c,t and internal matrix term

    t uv + z(bu+cv).

On the five residual variables write Q=xy in exterior notation. For type 10 we have S=Q. For type 11 the factor planes of Q and S meet in one line since each form and their sum have rank two, so we may take S=xr in a basis x,y,r,s,w. The index polar in eight variables is

    Q + bY + cZ + tT' + terms on b,c,t alone.

Y,Z,T' project to a basis modulo the factor plane of Q by nonsingularity. Capital letters denoting linear forms are also used for their coordinate vectors. Denote projection modulo the factor plane of Q by a bar. Use each matrix's own class origins. Translating the origins preserves the shared polar data. As before T=q+z for the quadratic index word q, up to an affine change of q.

Write Mᵥ,Mᵤ,M_z for the labels of F and use the analogous labels for J. Apply an affine shift of z by a common residual linear form to clear the mixed c slope of Mᵥ. Such a shift preserves the index polar and changes q by an affine correction. The two free labels now have residual slopes on t=0 of the form

    A + bE,       B + bG + cF'.

A,B are independent choices for the two functions. The slopes E,F',G are the same in both since corresponding labels have the same quadratic parts. They are unchanged at t=1, where A,B may change. We enumerate E≤F' in numerical order by interchanging the two free bits together with b,c and then repeating the shift of z. Indeed E and F' interchange, and G, the sum of the two off-diagonal mixed slopes, is invariant.

In the checker F' is named F. Quotient vectors use three bits, with r the low bit. We use units in which the ceiling is 3128/28 for j+f, where j=wt(J)/8. All J bounds below are unscaled. The F calculation uses units of 1/504.

## The J cost

On t=0, let h be the rank of A,B and g their rank modulo the factor plane of S. On class zero use the following lower bounds for j.

| h | Condition | Cost |
|---|---|---|
|0|all|4|
|1|g=0|8|
|1|g=1|10|
|2|g≤1|12|
|2|g=2|13|

Indeed the union of nonzero labels contributes half its size. The two affine components alone contribute 8 when h=1 and 12 when h=2, or more for inconsistent equations. If g=h their common zeros leave S of rank two on 5−h variables, so at least one quarter of those points are also in the union.

Number the three other classes on this half as 1,2,3 in b+2c order. The radical labels are affine with slopes

    l₁=A+E,    l₂=B+F',    l₃=l₁+l₂+G.

Use eight per class and four more for each nonzero slope by the weight of the radical label. When h=0 and all three slopes vanish use at least 32 on the entire half. A nonzero constant free or radical label suffices directly. Otherwise the [two-bit shear](mv8.md) clears the free labels, and the z=0 word retains the divided square of a rank-six polar. This contributes at least 16/2 beyond the 24 baseline.

On t=1 the radical label and completed discrepancy in J are

    λ = M_z + bMᵥ + cMᵤ + bc,     D = B₀ + MᵤMᵥ,

where B₀ denotes the constant of J and M its labels in this paragraph. The cost is 32+wt(λ)/4+wt(D on λ=0)/2. Since each of four restrictions of λ has polar S, this gives at least 40. The xor of their slopes is G. If G is outside the factor plane of S, at least one restriction is balanced, raising 40 to 42. If G=0 and E,F' are dependent, use at least 43. In this case λ is quadratic on the seven-space, and D retains its divided square top since the product of the two free polars is bcEF'=0. A weight of λ above 32 gives at least 48. At 32 its support is a five-flat. Each of the three avoiding hyperplanes contributes at least four discrepancy errors by restricted rank at least four. Each error is counted twice.

### The residual cubic

Let C be the cubic part of B₀ on class zero. The fourth part is the divided square of the full index polar. Thus the residual cubic of B₀ on class (b,c,t) is

    C + Q(bY+cZ+tT').

On the three nonzero classes at t=0 the discrepancy cubics are C+dᵢ with

    d₁ = QY + S(G+B),     d₂ = QZ + SA,     d₃ = Q(Y+Z) + S(G+F'+B).

These use the completion by the u,z pair when b=1 and the v,z pair otherwise. For lᵢ=0 and C≠dᵢ charge two more on that class. Either the radical label is constant one, or the discrepancy has at least four ones. For S=Q, C among the dᵢ, and lᵢ nonzero, charge one more when (C+dᵢ)∧lᵢ is nonzero. On the four-flat of radical zeros the discrepancy still has degree three. This condition is the independence of the two quotient vectors appearing in the checker.

On the paired half the discrepancy cubic is just the residual cubic of B₀. If it is outside the space of multiples of S, the class costs at least one extra above its contribution to 40. A nonminimum radical label already costs two extra. Otherwise the support of λ on the class is a three-flat. A cubic killed on both of two independent avoiding hyperplanes must be a multiple of their product in top degree. Thus on some avoiding hyperplane the discrepancy has degree three and at least two ones.

For type 11 the spaces of multiples of S and Q intersect in the line spanned by Qr. If the quotient of r lies outside the plane of the projections of Y,Z, at most one of the four paired cubics is a multiple of S. Otherwise at most two are. In the latter case, if C equals one of the dᵢ, none is a multiple of S because T' projects outside that plane. Take respectively three, two or four extra units. If G is outside the factor plane of S, at least one paired class has a nonminimum radical label. This improves the extra by at least one. For type 10 just retain the earlier paired bound.

It therefore suffices to test C=d₁,d₂,d₃ and a fourth category for all other C. This last category uses only the zero-slope improvements on t=0. In each case take the maximum with the initial bound on each half. These are the tests in jbound.

## The paired F half

Use the same expression for λ with the F labels. Put q₇=Q+bY+cZ+κbc for the polar on t=1. Let U=U₀+zU₁ be the quadratic correction from the mixed coefficient of X as in the [shared-coefficient test](detplane1024.md). Use L for the residual slope of U₁. Write e,f for the coefficients of b,c in U₁+b+c. The two paired discrepancy words are the inactive constant after completion and the mixed active parity coefficient. They cost at least one quarter of the sum of their weights above the baseline 16. Their xor δ has cubic part

    bcG + q₇(L+eb+fc).

Indeed λ has cubic part bcG, and the remaining cubic comes from substituting z=1+q in U and adding the two free labels on the active graph.

Whenever the displayed cubic is nonzero it costs at least four, by the cubic minimum sixteen. If it is not decomposable use six instead by the second weight 24 of the order-three binary Reed–Muller code on seven variables. In particular this stronger bound applies for all L≠0.

* If QL≠0, a decomposable cubic would have its three factors restricting to a basis of the span of x,y,L. Both b and c coefficients YL+eQ and ZL+fQ would have to be supported on this span. This is impossible by the independence of Y,Z modulo x,y.
* If L is nonzero with QL=0, the two coefficients YL+eQ and ZL+fQ are independent. A decomposable cubic with zero residual cubic has a factor in the span of b,c, forcing dependence.
* For L=0 and (e,f) nonzero, decomposability forces G+eZ+fY to belong to the factor plane of Q. Indeed the cubic has the form (eb+fc)Q+bc(G+eZ+fY). The two factors remaining after removing the class direction must restrict to a basis of the plane of Q. Otherwise use the stronger bound.

The zero-cubic possibility is L=e=f=G=0. Here λ is quadratic. Write its polar as S+bV+cW+ρbc. Both paired words have the same fourth part

    Γ(q₇) + bcEF' + q₇(S+bV+cW+ρbc).

The first two terms come from the constant and the product of the paired labels. The third comes from qλ. If the fourth part is nonzero each word weighs at least eight, giving four additional units. If it vanishes, its b and c coefficients show

    QY + YS + QV = 0,      QZ + ZS + QW = 0.

For type 11 these would force both projections of Y,Z to lie in the line generated by the projection of r. For type 10 we obtain V,W in the plane of Q, so λ has polar rank at most four. The [paired frequency estimate](pairvar8.md) on 128 indices now adds at least

    (7·128−128·4)/72 = 16/3.

Here the sign of λ has normalized Fourier absolute sum at most four on the half. This uses the squared-norm correction of [the balanced comparison](balvar8.md), which adds across disjoint supports, including the affine zero class below. Thus the paired price is always at least 20, increased to 22 in the stronger cases.

## The affine F half

Use A,B now for the free slopes in F. For class 0 the inactive labels are affine with these slopes. For classes 1,2,3 one of the three projections on v,u,v+u is affine, with respective slopes

    U'=A+E,    V'=B+F',    W'=U'+V'+G.

The other two have polar Q. Select the u projection on class 1, and v on classes 2,3. Let K₁,K₂,K₃ be the three selected slopes modulo the plane of Q. If q has initial residual slope p these are the projections of

    B+G+p+Y,     A+p+Z,     A+E+p+Y+Z.

This determines the projections of Y,Z from the three K values. Require them independent.

On each class use the [five-bit discrepancy formula](detthree1024.md). Denote the number of common inactive label zeros by s. On class 0 it is at most 32 divided by two to the rank of A,B. On a nonzero class let D be the affine slope and K the selected quotient slope. Write m(K)=8 at zero and 16 otherwise. Then

    s ≤ 32−(16[D≠0]+m(K)+m(K+bar D))/2

by the projection sum. Try every nonnegative multiple of four up to these bounds. This includes all possibilities by the quadratic weight values. Let v be four if L lies outside the plane of Q on the zero class, or D+L lies outside that plane on a nonzero class. Otherwise take v=0. This is the cubic minimum for the active mixed coefficient, since on a nonzero class its cubic is Q(D+L).

At the s zeros, the xor of the active and inactive mixed coefficients is U₁+bc. At L≠0 this forces at least m=max(0,s−16) disagreements there. For L=0 use m=s or zero according to the fixed mismatch pattern. The pattern is a singleton or its complement, since U₁ is affine. For a singleton at b₀+2c₀ or its complement, (e,f)=(c₀,b₀).

The comparison in units of 1/504, for a trial count a of wrong inactive constants from 0 through s, is

    126(32−s) + 252a + max(126v,108v+9(M−36a)) + 108 max(0,m−v−a).

Use M=16s−256 on class zero and M=18s−128(2+β) otherwise, with β=1 for type 10 and 2 for type 11. These are the [class frequency bounds](balvar8.md) with all four graph projections of polar S. A larger actual mixed count can only increase the price because each point costs at least 108 and can save at most 108 in the mismatch term.

## Finite comparison

Run [the checker](check_full4_S.cpp) with assertions enabled.

    g++ -std=c++17 -O3 -march=native check_full4_S.cpp -o fullS
    ./fullS

Each type gives 16,896 triples E,F',G. For each, first take the minimum J price over all its initial slopes without using the residual cubics. Try all initial slopes A,B for F. For pruning take no mismatch or cubic price and put all three K values at zero, which maximizes the respective common-zero bounds. Repeat with actual K values and then with L and the mismatch pattern. For L≠0 only its quotient and nonvanishing matter. Wherever the sum remains within 3128·18, incorporate the residual cubic comparisons in J using the specified quotient pair Y,Z. Type 10 has 1,848 such tests at 588 distinct inputs. Type 11 has 6,288 at 2,676 distinct inputs. None survives.
