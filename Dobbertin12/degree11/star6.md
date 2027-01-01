# Quartic surcharge for a common factor

Let x be six coordinates carrying the nonsingular quadratic part of T. Consider J on x and up to five further coordinates, with quartic top C the sum of the three products of distinct pairs in x, and no cubic purely in the further coordinates. If the alternating matrices on the further coordinates fill a linear space of dimension d≥1 with common factor, then

    wt(J) / 2^(number of further coordinates) ≥ 16(1−2^(−d))+4.

The argument also applies to a slice obtained by fixing one of the further coordinates first. A change of basis or affine shear among the further coordinates depending on x preserves the quartic top. In any six coordinates for x the top C is the divided square of the symplectic form. On the support of any six-variable polynomial of this top the coordinate Gram matrix exchanges the pairs in paired coordinates. The support has even weight and xor zero. It spans affinely and has at least eight points, as in [the six-bit support argument](radical6.md). It has at least three points outside any affine four-flat, by projection onto the two-dimensional quotient.

## Linear star

Choose coordinates so the function is

    J = y(a·v+D(x)) + M(x)·v + A(x),

where v comprises the remaining internal bits, a is the first d coordinates of x extended with zeros, D and M are quadratic or lower, and A has quartic top C. At each a≠0 the baseline is 1/4. If M is outside the span of a this rises to 1/2, including a=0 where the baseline is zero. Write δ for the number of such exceptions at a≠0 and η at a=0. We may assume δ+2η<16. Thus M has no component outside the coordinate d-space by the minimum weight 16 of a nonzero quadratic. We drop the unused coordinates.

For a nonzero c on d bits count h(c) where c·a=0 and c·M=1. Every positive h(c) is at least eight by quadratic minimum weight on the hyperplane. Summing gives

    ∑h(c) = 2^(d−2)(δ+2η).

Indeed off-span a,M with a nonzero give two independent constraints, and a=0 only one. Thus fewer than 2^(d−1) vectors c have h(c)>0. Choose a basis of the others, retaining a as the first d coordinates after changing bases. Now Mᵢ=aᵢℓᵢ for affine forms ℓᵢ, and η=0.

If D vanishes on a=0, a shift of v by affine forms of x clears D since every term of D contains an aᵢ. Then consider the average of J over v and y at fixed x. When a≠0 the points with a·v=1 supply the baseline. The remaining half contribute one half of the mean of J(x,0,Ka) over all alternating matrices K, since Ka is uniform on the perpendicular space of a. This follows at once in coordinates taking a to a unit vector. When a=0 the conditional average is at least J(x,0,0)/2 since J is then affine in v. Every polynomial J(x,0,Ka) retains top C, giving the asserted four extra units.

If M=0 after an affine shift of y the slice y=0 gives at least four, and y=1 gives the baseline, so we are done in this case too. In the remaining cases D is nonzero on a=0, so those points alone add at least half the quadratic minimum 2^(4−d) on that flat. The small check [check_star6.py](check_star6.py) shows that after a further shift of y by an affine form, M has weight sixteen, counted at points where its vector is nonzero, and δ≥8,8,12 respectively for d=2,3,4. The case d=1 always allows M=0. The support of M is an affine four-flat since one of its components has the full minimum weight sixteen. Outside this four-flat, the additional charge is at least 1/2 on the union of the support of A and the points with a=0,D=1. Indeed on a=0 the weight is A when D=0 and 1/2 when D=1. On a≠0 with M=0 the slice y=0 contributes A/2 above the baseline.

More precisely, these latter contributions give at least the larger of 3/2 and 2^(3−d), outside the exceptional set. When δ≥12 this suffices. For δ=8 the case d=2 is settled by 2^(3−d)=2. In d=3 with δ=8, if A has at least four points outside the flat we are done too. Otherwise A has exactly three such points and they must include the support of D on a=0 to avoid paying at least four units in total. The flat of M is disjoint from a=0 since η=0. In the exceptional d=3 row the check shows that this flat is determined by a alone. Its three outside A points must project to all three nonzero quotient values relative to the flat, by the xor condition. Hence at most one can belong to a=0, while D is nonzero at least twice there. This gives the required contradiction.

The check enumerates the ℓᵢ modulo 1+aᵢ and simultaneous affine additions. Use the former to make every ℓᵢ homogeneous, then choose the common shift to set ℓ₁=0. The remaining shift 1+a₁ sets the a₁ coefficient of ℓ₂ to zero after making ℓ₂ homogeneous again. All these changes preserve δ. For each remaining list with 0<δ<16 the check tests all common affine shifts.

## Affine families of dimension one or two avoiding zero

Suppose a family of alternating forms all have rank two and together with their direction span a space consisting of rank two and zero. If its dimension is d=1,2 and the family avoids zero, the extra J charge is at least two over its baseline sixteen.

Indeed the linear span of the forms has a common factor or all forms lie on three coordinates. To see this take two generators uv and uw. Every other member meets each of the two planes spanned by their factors since the sums have rank at most two. Any member without the factor u therefore lies in the three-space on u,v,w, and its presence forces the forms with u there as well. An outside linear coefficient costs at least 16/4 if present.

In the common-factor case write the function as

    y(v₀+a₁v₁+⋯+a_d v_d+D) + M₀v₀+⋯+M_d v_d + A.

If Mᵢ+aᵢM₀≠0 as a polynomial, there are at least eight cells with this mismatch, each costing an extra quarter. Otherwise M₀ has quadratic part divisible by a₁ (since a₁M₀ has degree at most two). Then every one of A+M₀D costs 1/2 above the baseline by summing over y. Its top is nonzero because the six-variable C has no linear factor. Indeed every hyperplane restricts the paired quadratic to rank four, so its divided square is nonzero there. Thus at least four points contribute, as claimed.

In the three-space case without a common factor write the form as

    w₁w₂+a₁w₂w₃+a₂w₁w₃.

Either the coefficient vector M violates M₃+a₁M₁+a₂M₂=a₁a₂ on at least eight points (translation by the radical vector), or the equation holds throughout. In the latter case the top parts of M₁,M₂ each lie in the ideal of a₁,a₂, by comparing cubic terms without one of these two variables. Thus the quartic part of M₁M₂ is divisible by a₁. The conditional weight agrees with that at w₃=0 since the radical translation preserves the function. The same argument applied to A+M₁M₂ completes the proof.
