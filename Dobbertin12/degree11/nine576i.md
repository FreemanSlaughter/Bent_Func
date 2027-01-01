# Excluding class I at 576

In [class I](nine576.md) let

    T=z(ab+cd)+u(ab+ef).

Use the [class J notation](nine576j.md), with b for the total inactive weight of B and c for the weight of C throughout the argument below. Let A be the B weight on label (z,u)=(0,0) and let Pᵢ be the four phase polars on these nine-bit sections. Section i of C has fourth part K+Γ(Pᵢ), where K is the fourth part of B on label zero.

## Finite comparisons

The [checker](check_nine576i.py) uses the output I.out of the [phase enumeration](check_phase576.py). The core bit order is z,u,a,b,c,d,e,f. The free coordinates carry k quadratic pairs followed by the listed coupling forms, in order. At each even c≥48 the spectral bound gives an upper bound on b as in class J. If the phase spectrum has only magnitudes zero and 64 and one free bit is unused, also use

    30b+27c ≤ 7288.

This is the [pair moment](cubicflat.md) since q is then bent on the remaining ten bits and the even-side defect starts at 253 instead of 113. Specifically drop the nonnegative right side after combining the two estimates and subtract 40·140 from 12888. The maximum c is below 384 in the spectral scan.

The [nine-variable comparison](planes448.md) between A and each C weight first reduces 5794 records to 4548. Try A=0,32,48,56,60 and even values up to 128 from 64 on. Larger A can be replaced by 128, at which the individual lower bounds on C weights are zero. The second test uses all the following cuts.

Consider a five-flat on the eight core bits on which T=0, meeting (z,u)=(0,0) in eight points. There are 216 such flats. The checker takes the 3-dimensional normal spaces, testing for an empty intersection with the support of T by Fourier inversion on the eight labels, then checking the cosets directly. Extend each flat by the three free variables. As in [class J](nine576j.md) the eight parallel sections have quadratic phases. At each trial c the rank test gives a minimum B weight a on the inactive flat. Use both the maximum over all cuts and

    Σ a ≤ 27A+48(b−A) = 48b−21A.

Indeed the checker verifies that points on label zero occur in 27 flats and every other point in at most 48. The incidence inequality leaves 2165 records.

Return to the four original sections and put Gᵢ=Γ(Pᵢ). Apply the [joint nine-bit comparison](nine544.md) to C weights dᵢ,dⱼ. Their expression dᵢ+dⱼ−dᵢdⱼ/256 must be at least the Gram floor for Gᵢ+Gⱼ, rounded upward through the possible small quartic weights. The checker bounds c below by choosing the smallest weight y at label i. Try y=0,32,48,56,60, or simply use c≥256 if all weights are at least 64. For each other label j minimize its weight against y and separately minimize the sum of the last two weights subject to their mutual comparison and both comparisons with y. All three weights are at least y. Take the largest of the resulting three lower bounds. For this minimum one may cap trial weights at 128, as all the floors are at most 92 and 128 paired with anything through 128 attains at least 128. The direct check at y=64 gives a bound at most 256.

## One common direction

Twenty records remain. All four polars have rank six and k=0. In each case a nonzero combination of the coupling forms is a linear form in z,u alone. Write h for the corresponding direction in the three free bits. Thus Δₕq is a nonconstant affine function of the labels. Every Pᵢ ignores h.

The four C words cannot all ignore h. Otherwise ΔₕC sums to zero over the labels. But summing its four restrictions gives a word whose quadratic part is the sum of the two Pᵢ on which Δₕq=1. Indeed in C=(Y₁−r)/4 modulo two the odd integer word Y₁ contributes nothing in that order after the three differences, by order-five divisibility by eight. The sign r contributes the phase polar at each label where its sign flips, since its difference is ±2 times r there. More explicitly, writing ℓ=Δₕq, the triple difference of r is congruent modulo eight to −2 times the sum of (−1)^(z+u)(1−2qᵢ) over the two labels with ℓ(i)=1. The quadratic part after division by four is therefore the sum of their two polars. The resulting polar sum is nonzero, as the four Pᵢ differ by the distinct label polars of T.

If A=0, the checker gives 256≤c≤268. Each C word has fourth part Gᵢ and so weighs at least 64. Thus each weighs at most 76, hence ignores h by [rank-six rigidity](last448.md). This is impossible.

Only the record k=0, coupling masks 1,2 and quadratic mask 8921088 permits positive A. Then c≤134, the four Pᵢ use only the six coordinates other than the free coordinates, and each Gᵢ+Gⱼ has multiplication rank seven on linear forms and Gram floor at least 48. If one C word vanishes the other three cost at least 144 altogether. Otherwise all four weights are 32 since the next weight is 48. Each support is an affine five-flat. Its volume of normals is K+Gᵢ.

If contraction by h of any of these volumes is nonzero then the four contractions agree and give the same nonzero decomposable triple. Hence each normal space contains the three-space of that triple. The sum of any two volumes is then a volume or zero, contradicting multiplication rank seven. Thus every volume ignores h, so h annihilates the defining normals and each C word itself ignores h. This also contradicts the common direction argument and excludes class I.

For reproduction use Python 3.10 or newer and NumPy 2 or newer, with assertions enabled.

    python3 check_nine576i.py path/to/I.out
