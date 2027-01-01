# The last two polar tuples on a varying plane at weight 1088

This finishes the [offset case](detplane_off.md). The essential additional information is in the signs of the internal transforms and the geometry of the seven core points carrying a particular label. All sums below use the prices of [the original comparison](mv8.md). Run `python3 check_detplane_tail.py` for the small enumerations in this proof.

Call the tuples I=(0,Q,P) and II=(P,R,0), where P=z₁z₂, R=z₃z₄ and Q=P+R. Write s=(U,V), i=(x,y) for a class index, with x the low bit. Thus

    Tᵢ = 1+Q+i·s.

Both have K=1, and the F radical on class 3 equals T. It also equals T on class 2 in I. In both cases the radical slopes on classes i are i. The two first F labels on class zero have zero radical slope. The remaining allowances are at most 80 and 64 respectively.

## The frequency-zero saving

On an active point in a nonzero F class a vanishing radical bit has price 11 and otherwise the price is zero. On an inactive point the radical one price is seven in addition to the baseline. For a nonconstant radical of slope i the weight on the class is 32, so the price is 18 times its number of active zeros. In I on class 1 this count must be 12. Indeed it is half the weight of a four-bit word of polar Q, multiplied by four for the two free bits. Thus the options are 12 and 20. In II on each of classes 1,2 the analogous four-bit word has polar R,P respectively, and the options are 8,16,24. A departure from the minimum in either calculation exceeds the allowance.

For the active zeros just identified use the zero-frequency estimate with their actual support S. The old loss bound 4·|S| can be replaced by

    (1/2) max_ε Σₐ ( |W(ε 1_S)(a)| − 8 )₊,

where ε ranges over signs and W is the eight-bit index transform. Indeed each occupied frequency has coefficient magnitude at most one half in the internal mean of X and incurs cost four from the loss in the correlation with Z. Choose signs for the absolute sum over S. This spends the frequency-zero correction only once. On class zero the minimum F discrepancy prices below correspond to inactive nonzero labels. More generally, an active zero label there would need inclusion in S, so we first specify how the zero-class labels are restricted.

The [checker](check_detplane_tail.py) enumerates the first two zero-class labels with their core slopes and constants and the third with any slope and constant. In each tuple the minimum discrepancy is four points, attained six times. The next possible value is at least eight. A nonminimum therefore consumes 56 units. In tuple I the rows with nonzero first slope have at most 24 units left after this increase. The checker verifies that every discrepancy count below ten has no active zero label. Ten or more discrepancies already cost at least 84 extra. Hence S is exactly the set described above.

In I, S consists of a six-point minimum quadric on the core, with U an affine function there and V free. It spans a five-flat. Every nonconstant affine form on this flat splits S with at least four points on either side, by the elementary six-point check. Thus only one character up to sign on the flat can agree with a choice of signs on all but at most one point. The clipped sum above has at most eight nonzero terms, each at most four before the factor one half. The new loss is at most 16, saving 32.

In II each of the two supports fixes the complementary pair of core coordinates. In the first, z₃,z₄ are fixed, U=P plus a constant and V is free. In the second, z₁,z₂ are fixed, V=R plus a constant and U is free. Translations on the two sets change only the signs of the individual six-bit transforms. If their absolute entries are b,c, the two class bits give two copies each of b+c and |b−c| in absolute value. Each b,c is at most eight. Thus the new loss bound is the maximum of Σ(b+c−8)₊, summed over 64 entries. The checker enumerates 128 choices of signs on each set up to global sign, giving 16 and saving 48.

Both savings exceed the allowances after a nonminimum zero-class discrepancy. We henceforth have exactly four discrepancies, and at most 48 units left in I or 16 in II.

## What the paired coefficient implies for the signs

Use the paired coefficient on u,w on the F half y=1. For each class there write

    Eᵢ = Aᵢ + M₁,ᵢ M₃,ᵢ + Tᵢ Hᵢ

in the notation of the [parity transfer](detplane_zero.md). On every agreement of the radical bit with T, each one of E costs fourteen additional units. On an inactive agreement it is a wrong constant. On an active agreement the two parity slices coincide and each one costs at least seven in the absence of a frequency charge. Hence E₃ vanishes, since a nonzero quartic would weigh at least four. The same is true of E₂ in I. In II the mismatch in class 2 is a codimension-two flat. On every hyperplane avoiding it a nonzero restriction of E₂ would have weight at least two, too expensive. Thus E₂ vanishes on the agreement set as well.

The residual polar of H is P in both cases. To prove this, write N for the common residual polar of the transferred uw coefficient. Equality of these polars holds on parallel halves by order-four divisibility. Thus H has polar N+P in both tuples. Since E₃ vanishes and the residual paired product has degree at most three, Q(N+P)=C in exterior degree four. This gives QN=0, in particular N cannot be P.

On J classes 0,1 the coefficient at v=L₁ is Y plus a class constant times L₁. Wherever the J radical vanishes this uw slice is constant D. Hence each one of the coefficient there costs at least six, either from D or an uncovered parity. In I both J radicals are minimum words of polar P. If N is nonzero, both this coefficient and its sum with the radical have weight at least sixteen on each class because L₁ is affine there. At least eight ones lie off the radical on each, costing at least 96. In II the J radical is zero on class zero, so N other than 0,P already costs at least 96 on that class. These costs are additional to the radical prices. Thus N=0.

## A nonzero internal frequency

The six minimum zero-class choices have the following direct descriptions, verified in the checker. Swap the two core pairs, class bits and first two internal bits together in II if necessary.

* In I, the label is (0,T₀,P+ℓ), with ℓ affine on the core. Choose δ so the label (0,1,δ) occurs on 28 active points.
* In II, the label is (P+ℓ,T₀+P+ℓ,0), with P+ℓ of weight sixteen. Take δ=0, again giving 28 active occurrences.

Let W be the seven corresponding core points. In either case the five inactive core points with zero label have P=ℓ, Q=1 and span the entire four-dimensional core affinely. On W we have P=ℓ+δ and Q=0. The inactive points with zero label must have A₀ zero except for at most one error, as errors cost 28.

Take the internal frequency (0,1,δ). Its sign coefficient on the selected class-zero points is (−1)^A₀. On active agreements in classes 2,3 it has magnitude one half and sign

    (−1)^(Aᵢ + M₁,ᵢ (M₃,ᵢ+δ)) = (−1)^(Hᵢ+δM₁,ᵢ).

Indeed the frequency pairs to one with the radical, so one can compute on v=0. Use Eᵢ=0 at these points. The sign exponent on the right has residual polar P.

The slope in s of A₀ on W is constant. For class 3 the identity E₃=0 holds everywhere. Using the cubic difference between classes 3 and 0 shows that the vector of coefficients of U,V in A₀ has the form

    dP + hQ + an affine vector on the core

for constant vectors d,h. Indeed one paired label has polar P and the other is affine, H₃ has polar P and T₃ has polar Q. The coefficient of UV in A₀ is constant. It must be zero since otherwise all five inactive core points with zero label would contribute errors. The remaining affine restrictions in s must vanish identically at all five points, because one nonzero restriction contributes at least two errors. These points span the core. Substituting P=ℓ and Q=1 therefore determines the affine vector in the display as dℓ+h. On W the slope becomes dδ+h.

## Absolute Walsh sums

Form the signed index word equal to the actual internal sign coefficient on the selected active points of class 0 and the active agreements in classes 2,3, zero elsewhere. Let m be its squared norm. By the weighted [frequency bound](mv8.md) these cells cost at least 18m minus 128 times the average magnitude of the unnormalized eight-bit transform. This follows by multiplying the cell estimate by its sign magnitude, using its actual sign in the sum against X. No earlier frequency charge uses these cells.

The triangle inequality bounds this average by the sum of the corresponding averages of the three six-bit transforms, each normalized by 64.

* The first section has average at most 36/16. Its transform is supported on a single radical frequency by the constant slope, and is four times a transform of seven arbitrary signs on W. The checker tries all such signs. The weaker Cauchy bound √7 would also suffice.
* On a full active section i=2 or 3, summing first over the two radical coordinates leaves two four-bit sign transforms of quadratics of polars P and P+Q=R, up to frequency translations and signs. Indeed Tᵢ=1 is the equation i·s=Q. The factor two from the free bit cancels the sign magnitude one half. Each transform has four entries of magnitude eight, so the average is one.
* In II only the class-3 section is full. For class 2 the core omits one setting of the first pair. The analogous two transforms are those of P and R with that setting removed. Their absolute sums are 24 and 48 respectively. Indeed any three signs on a two-bit space have absolute sum six under the transform, and the other pair contributes four or eight. The average is 72/64.

In I the average is at most 36/16+2=17/4. With m=28+64/4=44 this costs at least 248, exceeding 48. In II it is at most 36/16+72/64+1=35/8. With m=28+56/4=42 this costs at least 196, exceeding 16. This eliminates the final plane cases.
