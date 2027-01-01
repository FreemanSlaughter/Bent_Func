# Balanced rank eight, varying matrices, paired J and affine F on u,v

Finish the type (1,0) rows of [the balanced comparison](balvar8.md). We use its conventions, with the label masks in order v,u,z. For J, completing uv gives the discrepancy

    D + zλ,   D=A_J + Lᵤ,J Lᵥ,J,    λ=L_z,J + b_J Lᵥ,J + c_J Lᵤ,J + b_J c_J.

Thus in addition to the baseline 64, λ costs 1/4 per one, and D costs 1/2 per one where λ=0. We denote by U,V,Z the common restricted polars of the u,v,z labels and use Q for the residual q polar. Pair 21, for instance, means half-ranks two before and one after adding Q. In all the following comparisons the active uv parity price from the program is included when specified.

## One direction

Here (b_J,c_J)=(t,0). The F image reaching zero has no survivors. For the other image take (b,c)=(t,1) up to a change of the class origin. The 13 rows fall into four groups.

**V zero, U=Q, Z of pair 13.** The floor is j=80, f≥28.44. On each half λ has rank two, so it must have minimum weight 32 or it costs eight more. Its support misses a hyperplane where D retains at least four ones since its restricted top on the half is the divided square. Thus j≥84.

**V=Q, U zero or Q, Z of pair 33.** Here j≥92, f≥18. On one half the inactive label M is affine, and the bound used four for that half since the inactive constant E has nonzero top C₃+Q∧Z. In fact this forces at least twelve ones by [the six-space observation](balvar8.md). Thus the half costs at least six, since a nonzero affine label would itself cost at least sixteen. The other half still costs at least fourteen by its inactive label. This gives j+f≥112.

**V of pair 13, one of U,U+V equal to Q.** Here j≥76 with an affine λ on one half, and the full price including parity is greater than 110. The affine half was priced at four above its baseline. If λ is nonzero it adds at least sixteen instead. Otherwise the constant discrepancy has top C₃+Q∧V. By the six-space observation it has at least sixteen ones, costing eight in place of four.

**V of pair 21, both U and U+V of pairs in 22,23,32.** Here λ is affine on one half, j≥76 and f≥16856/504 including neither the extra parity nor any new charge. The parity bound has charged eight occurrences, for a combined price above 111. If the constant discrepancy top C₃+U∧V is not decomposable and is nonzero, then that affine half costs at least six above the baseline instead of four, by the [Reed–Muller weight gap](../spectral/zero.md). If both uv parity tops are nonzero then at least eight more occurrences must be charged. Either increase is enough.

To see that one of these alternatives holds, write Q=V+p with V=p₁+p₂ and p=ab on a third independent pair, possible by rank additivity. The two parity tops are p∧U and p∧(U+Q). Suppose one vanishes and write Y for U or U+Q accordingly. Then

    Y = a∧r + b∧s + εp

with r,s using none of a,b. Since Y has rank at least four, r,s are independent. The constant discrepancy top has form

    p₁p₂ + V∧(a∧r+b∧s+δp)

for some δ. It is nonzero by the first term. At δ=1 contraction in a,b gives V, which has rank four, impossible for a decomposable four-form. At δ=0 the single contractions V∧r and V∧s are independent by injectivity of multiplication by V on one-forms, whereas the double contraction vanishes. For a decomposable four-form the restrictions of the two contracting vectors to its four factors would have to be dependent, a contradiction. This finishes one direction.

## Two directions with residual rank six

Now the two classes of parameters can be written t₁,t₂ with F couplings (b,c)=(t₁,t₂). By a change of basis on u,v the 12 rows have the following three patterns. The J parameters can differ by a translation. Its four radical polars form the multiset Z,Z+U,Z+V,Z+U+V.

* The nonzero u,v polars are Q with the other polar zero after a basis change. The z pair is 30 or 31. The radical masks give either two each of 30,03 or two each of 31,13. The printed prices are j≥86, f≥23.
* The three u,v projection pairs are 12,21,30. The radical pairs are 03,12,21,30. The price including parity equals 3128/28.

In the first group the inactive label M has zero polar on one class, and a component of polar Q on the other three. Thus these three each cost at least 28/4. On the matching class a nonzero affine label costs eight. Otherwise the constant E has at least eight ones. Indeed C₃+Q∧Z on this six-space is dual to a rank-six alternating form. This is immediate for Z=Q. For Z of pair 31 the product Z+Q on two factors has trace zero since Z has full rank, so the [six-space formula](balvar8.md) gives dual Z. Consequently f≥25.

Each of the two radical masks of pair 30 or 31 forces at least one additional constant error. The top of D is C₃ and multiplication by the radical polar gives the volume element since the trace is one. This adds one to j, yielding j+f≥112. In the second group the radical of pair 30 gives the same extra half unit, since U∧V is a multiple of Q in the exterior algebra. This suffices.

## Two directions with residual rank four

There are 43 rows. We will use the global active uv parity word

    W = (Mᵤ+t₁)(Mᵥ+t₂) + H(x,q+1)

for some quadratic or lower H on x,z. Write Pᵤ,Pᵥ for the full x polars of the two labels in F. The degree-five term of W is

    q∧(t₁∧Pᵥ + t₂∧Pᵤ).

Here in exterior expressions each affine bit denotes its linear part. If either U or V lies outside {0,Q}, this term is nonzero. Indeed choose paired coordinates with q polar Q+t₁s₁+t₂s₂, where Q uses four coordinates and s₁,s₂ are the residual radical coordinates. Such a basis exists since the two class covectors have isotropic span by the residual rank. If the term vanishes then Q∧U=Q∧V=0, by comparing the coefficients with exactly one t. Hence U,V use only the four paired coordinates. This follows by separating out the radical factors and using injectivity of multiplication by Q on one-forms. The coefficient with both t bits now gives

    s₁∧U + s₂∧V + Q∧ℓ = 0

for some linear form ℓ. Comparing s₁ and s₂ puts U,V in {0,Q}, as claimed. Thus any outside projection forces eight parity occurrences.

Here are the rows grouped by the unordered three pairs of the u,v projections.

| Pairs | Further description | Price from the check |
|---|---|---|
| 02,02,02 | all seven pairs 02 | j≥72, f≥33.77 |
| 02,12,12 | | j+f≥110.22 before parity |
| 12,20,21 | | j+f≥110.66 before parity |
| 13,20,31 | | equality with the ceiling including parity |
| 02,20,20 | Z of pair 12 or 21 | j≥84, f≥26.88 before parity |
| 02,20,20 | Z of pair 13 or 31 | j≥86, f≥21 before parity |
| 02,20,20 | Z of pair 22,23 or 32 | j≥88, f≥21 before parity |

In the first row the radical λ is affine on each class. A nonzero such label costs at least eight in place of two, enough by the exact bound f≥17024/504. Thus λ=0 everywhere. After putting b_J,c_J equal to t₁,t₂ up to constants, the cubic terms imply t₁∧Pᵥ+t₂∧Pᵤ=0. Both full polars are in the ideal of t₁,t₂, so their product is divisible by t₁. On each t₁ half D has the rank-six divided-square top and therefore at least sixteen ones. Thus j≥80.

The next two rows fail immediately by adding eight parity occurrences as proved above, at 3/14 each. In the fourth row an affine radical appears on one J class. A nonzero affine departure would already cost more, so λ must vanish there. The top of D on this class is the divided square of Q plus Q times a polar of pair 13. This top is nonzero since the latter polar has a nonzero radical term (adding Q has rank six). This supplies the extra error needed.

### The last three rows

Choose a basis with U=Q,V=0. Write

    a=(1+t₁,t₂),    M=a q + d,

where d is a vector of quadratics affine on each class. This switch of u,v does not require translating the parameters of F, and we may continue to use the same Z. Let p be the total number of indices with M nonzero. On the three classes a≠0 at least one component has rank four and hence p≥72. On the matching class a=0 a nonzero M would add at least 32.

For Z of pair 12 or 21 the exact separate f bound in the check is at least 13552/504. The matching class was charged (18·64−128·6)/72=16/3 from the whole-class projection. For clarity, the zero matrix class t₁=t₂=0 costs at least 6+(16·40−128·3)/72 since s=40 and the projected B₀ is 3. The two other nonmatching classes each cost at least six. These three bounds together with 16/3 give 13552/504 in either order of the z ranks. A nonzero M on the matching class would raise its contribution from 16/3 to at least eight, which is impossible.

For Z of pair 13 or 31 a nonzero M on the matching class already costs too much since 104/4+86=112. In its absence the inactive constant E has at least eight ones on the matching class. Indeed Z or Z+Q is a product of two independent coordinates complementary to the support of Q by rank additivity. Then the top of E is a divided square on six coordinates. For Z of pair 22,23 or 32 the matching label must vanish by the same count without needing a constant correction.

Suppose henceforth M vanishes on a=0. On a≠0 write λₐ for the determinant of a,d on that class. It is affine. If all three vanish, the [two-bit shear argument](mv8.md) gives d=aL with L affine on the full x space. Then p≥88, since the rank-four restricted q+L has nonzero bias on just one class and its least weight there is 24. Also W has quartic top t₁t₂Q. Indeed M+(t₁,t₂) equals (t₁,t₂) when q+L=0 and (1,0) otherwise. Thus W has weight at least sixteen.

If at least two λₐ are nonzero, two classes cost at least 40 points each towards p instead of 24. This follows from the three-scalar count with one nonzero affine and two rank-four projections. Thus p≥104. If just one is nonzero, use the two scalar projections perpendicular to the other two classes. Each vanishes on its own class and the matching class. On the remaining two classes it is q plus a single affine function, since its residual slope in d is affine in the class parameters and vanishes on two classes. It therefore counts at least 56 by the rank-six bound on the union hyperplane. The third projection counts at least 24+24+32, yielding p≥96. Thus in all cases p≥88, and if p<96 we have at least sixteen parity points.

This suffices for Z of pair 13 or 31 by 86+88/4+8/2=112. For Z of pair 22,23 or 32 either 88+96/4 suffices or use 88+88/4+16·3/14.

Finally for Z of pair 12 or 21 any nonzero constant λₐ gives p≥64+24+24, impossible. If some λₐ is nonconstant, the cubic tops of W on the four classes cannot all vanish. Indeed these tops are Q times the sum of the residual linear part of λₐ and a common linear form from H, taking λ₀=0. Multiplication by Q on one-forms is injective. Thus there are at least eight parity points, enough beyond the checked price 84+13552/504. In the absence of any nonzero λₐ we already have sixteen.
