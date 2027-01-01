# Weight 512 in degree nine, the six-variable residue

We exclude [type II](types512.md). Work in coordinates (a,b,u,d,c,z) followed by five free coordinates. On the even half T=zab+u(ac+bd). Below, b,c as **weights** have the meaning of the [four-section comparison](planes448.md), distinct from the coordinate names. The odd phase q differs from T by a quadratic or lower word. Write r=(−1)^q and

    B=(Y₀−2T)/4 mod 2,     C=(Y₁−r)/4 mod 2,
    b=wt(B on T=0),        c=wt C.

Use the [defects](../spectral/cubic.md) and [minimum-weight exclusion](../spectral/minimum.md). With j counting positions on T=1 with |Y₀|=2 and z₀,z₁ counting occurrences of Y₀=0 and Y₁=r respectively,

    d₀=224+3b/4+j/2+z₀,     d₁=3c/4+z₁,     z₀≥1,    c≥48.

The value d₀ is even. We use the [integer checker](check_typeii512.py) with the earlier four-section table.

## Phase forms and inactive sections

Put a nonsingular part of the quadratic difference on the five free coordinates into k pairs. Remove mixed terms involving these pairs by shifting the paired coordinates by linear forms of the first six bits. The remaining 5−2k directions couple to the six bits by a space of ℓ independent linear forms. The [support bound](types512.md) gives 2k+ℓ≥3.

Enumerate the coupling spaces by repeatedly adjoining the least vector outside the current span in the desired space. Thus each new vector must be the least member of its coset, and the generators are increasing. For the quadratic on the six bits, take a complement of the span of

* products of a coupling form with any linear form, from shearing the unpaired free coordinates,
* contractions of the cubic part of T by coordinate directions, from translating the odd half independently.

These are changes of the homogeneous quadratic part. Affine terms may be removed by a common sign modulation. Gaussian elimination gives a complement spanned by quadratic monomials. We obtain 9917 forms, with possible equivalences.

Let S(m) be the sum of the m largest absolute unnormalized Walsh coefficients of r. Use the bound

    d₁ ≤ S(1024+d₀/2)/128−32−d₀.

Its right side decreases at rate at least 3/4 since by Parseval the 1025th largest magnitude is at most 64. At d₀=226 it is at most 254, and 7881 forms allow d₁≥36. Therefore c≤338 and d₀≤516.

Take all codimension-two directions on the first six bits having a translate on which T vanishes. We retain the five free bits. Each direction has four parallel nine-flats, and exactly one inactive flat. The checker finds the following two families, with the T weights divided by 32.

| Four weights in increasing order | Number of directions | Maximum incidence of inactive flats |
|---|---:|---:|
| 0,4,4,8 | 6 | 3 |
| 0,4,6,6 | 16 | 6 |

Together the 22 inactive flats cover T=0. All four restrictions of q on each direction are quadratic or lower. Indeed a cubic with one zero restriction has no cubic term along the direction. The checker recovers their ranks from the maximum transform magnitudes by averaging over four frequencies. For a direction let A be the restriction of B to the inactive flat, and let R be any parallel restriction of C. Both are quartic or lower. If P is the polar of the restricted phase, A plus any translate of R has fourth part Γ(P) as in the [previous comparison](planes448.md).

For each c and z=min(z₁,80) the four-section table gives a lower bound on m=wt A. The cutoff at 80 is valid since the four zero bounds are each at most 20. The earlier table extends to m=376, sufficient for lower bounds since at that weight its individual comparisons admit every allowed R weight. Use the maximum of these bounds, and their sum in each family divided by its maximum incidence, as lower bounds on b. For the upper bound enumerate even d₀ with 226≤d₀≤516 satisfying the spectral inequality with d₁ replaced by 3c/4+z, and use 3b/4≤d₀−225.

Grouping by absolute spectrum and counts of rank lists within each family gives 83 profiles, of which just two survive.

* In 42 forms eight directions of the second family have all four ranks eight. The remaining directions have all ranks six. Here 256≤c≤264, b≤84 and each rank-eight direction requires m≥56. For every such form its eight rank-eight inactive flats have maximum incidence four. Thus 4b≥8·56, impossible.
* In seven forms every rank is six. The checker verifies that each normalized phase ignores the last bit h and is bent on the other ten.

## A moment and an invariance argument

Set D=ΔₕB and E=ΔₕC on the ten-bit quotient. Both are cubic or lower and D+E is quadratic or lower since T,q ignore h and the fourth-order coefficients of the Y words agree modulo eight. The [support moment](cubicflat.md) gives

    8408−30b−27c−36z₁ ≥ c−wt E + wt(D on T=0) + 9 wt(1+D on T=1)
                        + 12j + 40(z₀−1).                           (1)

Indeed the odd-side inequality there uses only bentness on the quotient. In its even-side inequality the 128 active pairs become 256, contributing nine each when D=0 except for a loss at most eight per exceptional occurrence. Substitution of d₀,d₁ gives (1).

Drop the nonnegative right side of (1) and combine with the four-section comparison. The checker gives the following outer bounds. Choose an inactive flat of smallest weight m in the second family, so m≤6b/16. We use the quartic weight gap below 64.

| c | Maximum b | Upper bound on m |
|---|---:|---:|
|48–100|208|78|
|128–168|165|60|
|192–214|107|32|
|256–310|49|0|

We show E=0 in all four ranges. Each R of weight d contributes at most d to wt E. If m+d<88 then R ignores h. Indeed all sums of A with translates of R have weight below 88 and fourth part a rank-six divided square. Hence they ignore h by [nine-variable rigidity](last448.md). This forces the h difference of R to be constant and thus zero in this weight range.

The same invariance holds for m≤60 and d=32. The mean weight of the translated sums is m+d−md/256≤84.5, and each weighs at least 64 by the six-variable Gram bound on eight parallel sections. Therefore at least (88−84.5)/24=7/48 of the translations give weight below 88. For each, the h differences of A and the translate of R coincide. If ΔₕR is nonzero, its full nine-variable weight is at most 64. The matching translations form a coset of its period group, whose size is at most 64 because a nonempty support is a union of cosets. This contradicts 7/48>64/512.

* At c≤100, wt E≤c is below the cubic minimum 128.
* At 128≤c≤168, m≤60 forces d≥32 on all four sections, since m<64. All d=32 sections ignore h, and the others weigh at least 48. At most two others occur, of total weight at most 168−2·32=104.
* At 192≤c≤214, m≤32 forces d≥48 by the mean bound m+d−md/256≥64 and the quartic gap. Only sections of weight at least 56 can contribute. At most two do so, with total at most 214−2·48=118.
* At 256≤c≤310, m=0 forces d≥64. For c≤302 at most one section reaches 88, and its weight is at most 302−3·64=110. For c≥304, (1) gives b≤6. Thus B vanishes on every inactive flat by the quartic minimum. Some such flat contains a zero of Y₀. There the indicator 1+Y₀/8 modulo two has degree at most five by the Walsh divisibilities, forcing z₀≥16. But 8408−27·304<40·15.

This proves E=0 by the ten-variable cubic minimum.

## The remaining quadratic

Now D is quadratic or lower. On the quotient wt T=256 and wt(T+D)≥256. Indeed the cubic part has no linear factor, and its divided square vanishes because every two displayed triples meet. The [low-weight classification](cubicfactor.md) excludes all smaller weights on ten bits. The minimum and factored types have a linear factor in the cubic part, while two disjoint triples have nonzero divided square.

Writing w=wt D, we get wt(D on T=1)≤w/2 and thus w/2≤wt(D on T=0)≤b. The bound b≤208 leaves only w=0,256,384 by the quadratic weight formula. In (1) the two D terms together cost at least 2304−4w. The checker imposes b≥w/2 and subtracts c+2304−4w from the available left side. Its maximum remaining allowances in the three cases are −1064, −210 and −328. This finishes the exclusion.
