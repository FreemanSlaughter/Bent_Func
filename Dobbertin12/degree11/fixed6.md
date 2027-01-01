# Weight 1152, a triple with constant quadratic classes

Continue in [the single-triple notation](simple.md). We complete the case of constant class maps. The classes have types

* 0, when γ=0 and N=0,
* A, when γ=0 and N has rank one,
* B, when γ=1,
* C, when γ=0 and N has rank two.

Their cell minima are 1/8,1/4,5/16,3/8. For B complete the product in u using a linear shear by v and absorb the resulting pure v quadratic by translating v. This gives δ(v)+u₁u₂ plus affine terms. For the others sum the sign first over u, leaving just those v with Nᵀv=H. The formulas below follow from this description.

### Lower bound for J of type A

We claim j≥19. Normalize the mixed term as v₁u₁. The three labels of the triple in [the earlier estimate](z2.md) are the components of L_J with u₁ added to the first. Half of the nonzero and zero combinations together have weight 32. With three independent labels the union size l is at least (4·32+3·16)/4=44. With two independent labels l≥40 and if l<44 the only remaining label has weight 16. Then the discrepancy D₀ has quartic C plus a term with a linear factor and weighs at least four.

With a single label write S=u₁+L₁(x), B'=B_J+H_J·u+S and d=|B'|. It suffices that d+2|B'=1,S=0|≥12. If B' is independent of u₁ then d≥8 and the additional term equals d. Otherwise the derivative in u₁ is quadratic or lower with weight w≥16. We have d≥w/2, so only w=16 needs attention. In that case each section at a fixed u₂ gives a pair differing on an affine four-flat, and each member has at least three ones outside it by the six-bit support bounds. Thus d≥11 and the contribution from coincident ones also gives |B'=1,S=0|≥3/2. This proves the claim.

### One class is zero

In all cases j≥14 and h≥3.5. When F is zero and J is nonzero, apply the [profile calculation](check_fixed.py) using (2) of simple.md and j≥19. The remaining H_F profiles are zero, a single T, or two independent components with scalar (half-rank,n,q) triples (1,4,12), (3,0,36), (3,4,24). The first two fail by the Fourier estimates in simple.md giving j+h<20.38 or <22.05, respectively. The last requires j≤19.5. Thus J has type A, but its H_J projection beyond u₁ is nonzero since all the H_F polars are nonzero. This costs at least 16·(1/2−1/4) above the type-A baseline, impossible. Both classes nonzero are also impossible since 19+7>361/14.

When J has type zero and F type B or C, it follows that H_J=L_J=0. Indeed type C has h≥10.5. Type B has h≥8.75, and on every active cell P has odd parity from the product of the triple and u₁u₂. Charging 1/16 per cell using 324−X²≥224P gives a total of at least 11. Both force j<15.5.

Now the F labels are affine. In type B after the constant-class shear above they are still affine. A nonzero v label costs at least 12·(7/16−5/16)=1.5 extra on inactive cells, impossible. With no v label every active cell has amplitude 3/8 at zero, also impossible even without the P charge. In type C the zero-frequency magnitude is zero or 1/4. Indeed the kernel of Nᵀ has dimension one, so the two summands over the coset are either equal or opposite. Writing k for its nonzero vector, the zero magnitude occurs when the bit

    R=L_F·k + [H_F=0]

is one. This is quadratic of rank at most two since the labels are affine. If n,q are its inactive and active counts, the cost is at least 14+10.5+n/8+5(36−q)/56, impossible by the scalar profiles.

### Type A for F and zero class for J

Take F's mixed term to be v₁u₁, and write Y=H_F, y*=(1,0), M=(L₂,L₃) from L_F. The sign amplitude at zero is 1/4 for Y=0, is 1/2 if Y=y* and M=0, and zero otherwise. For Y=y* there is a peak of amplitude 1/2 at frequency ((0,M),0) regardless of the first v label. Let n,q,m be as in (2) of simple.md for Y. Write s for the inactive count of Y₂. With the same parity charge as before we obtain a minimum for F of

    7 + (28−n)/8 + s/4 + (5(36−q)/2 + 3(36−m))/28.                (3)

Add 1/4 for each Y=y* cell that has M≠0 on the inactive side or M=0 on the active side. The [finite check](check_fixed.py) tests the same scalar profiles as in simple.md, using (3) in place of (2) there. For nonconstant Y the following are all remaining rows. The column i denotes the maximum half-rank of its scalar components. All nonzero polars in each row coincide. Write A for the count of Y=y* on the two sides.

| i | A inactive | A active | Remaining allowance |
|---|---|---|---|
|0|16|16|1/14|
|1|18|30|5/14|
|1|20|28|3/14|
|1|22|26|1/14|
|1|24|24|1/2|
|3|28|0|2/7|

For i=0, j<15 forces H_J=L_J=0, so M is affine and must vanish on the inactive part of the Y=y* half. As in simple.md this forces it to vanish on the active part too, impossible. For i=1, j≤16.5. The J projection H_J has just one scalar direction, with component R of weight 16. At most ten additional positions are allowed for L_J outside R. Thus its components span at most one dimension modulo R, by the same outside-union calculation as in simple.md. On Y=y* the corresponding components of M satisfy the same linear relations. Indeed any relation modulo R on J leaves an affine correction modulo the corresponding Y component on F. Its restriction to Y=y* agrees with an affine function on x. If nonzero there, it would be nonzero on at least 12−(28−A inactive) inactive points, exceeding the allowance at 1/4 each. It follows that M takes at most one nonzero value on Y=y*. At least 22 active cells have this same value, giving a common-peak charge of at least (9·22−32√22)/28>1/2.

For i=3 the labels H_F take one fixed value y* throughout the inactive side and another fixed nonzero value on the active side. Here j≤18.5+2/7. Thus H_J has a single independent component R of weight 28 and L_J has at most one position outside R. In fact each L_J component must be zero or R, since the [six-bit bounds](finish6.md) give at least six positions outside otherwise. Hence M on the inactive side is affine and vanishes there, and on the active side it is constant. On the active side the u frequency equal to H_F+y* then gives the same amplitude-1/2 peak at ((0,M),H_F+y*) throughout, impossible.

Finally let Y=y* identically. Thus H_J=0 since any nonzero affine projection would give j≥20. The remaining necessary inequality, writing n',q' for the counts of M≠0, is

    j + 16 − (q'−n')/4 ≤ 361/14.                               (4)

If M has only affine components then q'−n'≤12 by summing the scalar differences (at most eight each) and halving. For polar span of dimension one excluding the polar of T we have j≥15.5 and q'−n'≤24, since two differences are at most 20 and one at most eight. In the latter case sharpen the bound as follows. A difference above twelve requires half-rank at least two, giving j≥16. The resulting lower bound is 26. If the polar of T occurs, then j≥17. Unless the corresponding component equals T its difference is at most four, so q'−n'≤22. If it equals T then q'=36 and M on the active side has at most two values. The two peak groups together add at least (9·36−32√72)/28, contradicting the allowance above 17+7 in (3).

If the polar span has dimension two and excludes T then j≥16.5, so (4) requires q'−n'≥27. All three scalar differences must equal 20 since the next possible value is twelve. Thus adding T to each component gives three rank-two functions of positive bias. Their sum is T and their polar planes form a direct sum by rank additivity. The product of their biases is therefore the bias of T, a contradiction. This closes the constant classes.
