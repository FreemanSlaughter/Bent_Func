# A defect floor for the second pencil at weight 712

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**The [pencil n1](low712.md) requires b≥40 and hence even defect D≥344.** The method also gives a uniform comparison on a quadratic eight-flat when the odd correction has the prescribed divided square as its fourth part. Run `bash verify_n1_high712.sh` for the [finite calculations](n1_high712_checks.txt).

In coordinates a,b,c,d,e,f,g,h on the eight-bit core and three labels z, the residue has restriction

    T_z = z₁(ab+cd) + z₂(ab+ef) + z₃(ab+ac+gh).

Let P_z denote its polar. In label order 0 through 7, with z₁ the low bit, their ranks are 0,4,4,4,4,4,6,8. Write Γ and Γ₃ for the second and third divided powers. The odd phase q differs from T by a quadratic or lower word, so the eight phase polars are J+P_z for an arbitrary alternating form J. By [integer expansion and agreement of the fourth coefficients](ff704.md), the corrections B,C have degree at most four on each section and have fourth parts

    B_z : K + Γ(P_z),       C_z : K + Γ(J+P_z),

for one common four-form K. Continue with the [usual costs](phase576.md), particularly b=wt((1+T)B), c=wt C, ρ=(−1)^q Y₁ and e≥3c. The inequality D≥1+7w/16+3b/4 is D≥312.5+3b/4 here.

## The case K=0

The inactive word (1+T_z)B_z has degree at most six on the section and sixth part Γ₃(P_z) because P_z Γ(P_z)=Γ₃(P_z) in the exterior algebra. Its matrix of second moments on the section is the dual of that six-form by extraction of complementary coefficients. At rank r>0 the cost is at least r+2 by the [Gram argument](full704.md#the-residue-side). The constant row is nonzero and orthogonal to all affine evaluations. The matrices on labels 6,7 have respective ranks two and eight. This gives b≥14 and D≥324. The [correlation identity](dc704.md) gives

    Σρ/8 − 3c ≥ 128+4D ≥ 1424.

On an eight-flat write s for the sum of ρ divided by eight, d for the local weight of C, and j for the rank of the phase polar. Each character sum of Y₁ on the flat has magnitude at most 512 by averaging the full character sums over the eight label frequencies. The normalized absolute Walsh sum of the section phase sign is 2^(j/2), giving s≤64·2^(j/2). Also s≤288−d/2 by the bounds ρ≤9 and ρ≤5 on C=1. The following bounds hold on every such section with K=0.

| j | 0 | 2 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|
| Minimum d | 0 | 0 | 16 | 32 | 46 |
| Maximum s−3d | 64 | 128 | 184 | 176 | 127 |

At rank eight use the [quartic minimum](quartic8.md) with its [third normal form](form292.md). At rank six, split into four translates of a nonsingular six-space. The dual of the fourth part there has rank six, giving at least eight ones on each by the same Gram argument. At rank four the fourth part is the volume of the four polar coordinates. For d>16 the [weight gap](cubicfactor.md) gives d≥24, so s−3d≤256−72.

**The minimum case at rank four.** If d=16 then C is the indicator of one affine four-flat. Its top specifies the annihilator of its direction, so the four-flat is a coset of the radical. In coordinates x on the four-bit quotient let R(x) be the sum of ρ on the radical coset. Write the phase sign on the section as u(x) times a character of the radical variables, where u is a nonsingular quadratic sign. Put H for the unnormalized Walsh transform on the quotient and ε=Hu/4, a sign. Then |H(uR)|≤512 by the section bound. Set

    δ=512−ε H(uR) ≥ 0,         Σρ = 2048−Σδ/4

with the sum over the section, using Walsh inversion. If δ were zero the inverse would give R=128 identically. More precisely |R(x)−128|≤Σδ/16 at every x. On the coset where C=1, R≤80. Thus Σδ≥768, s≤232, and s−3d≤184 as claimed.

A rank zero, two or eight in any label now puts the total below 1424. The eight ranks belong to {4,6}, with at least one four. Translate labels just to put one rank-four polar at zero. The [checker](n1_high712.cpp) lists every rank-four J by taking each of the 200,787 support four-spaces in reduced echelon form and all 28 nonsingular alternating forms there. In every row reaching the required bound there are at least four sixes, so c≥4·16+4·32=192.

In this case the sign of q has Walsh coefficients divisible by 32 since this holds on every section of rank at most six. The polar of the next digit is dual to the third divided power of the cubic part by the [spectral calculation](../spectral/cubic.md). Here this is the dual of the sum of Γ₃(P_z) on the eight-bit core, extended by zero on label coordinates. Indeed summing over the labels keeps precisely the terms involving all three labels. Its rank is eight, so the second digit weighs at least 960. The same spectral bound gives 3c≤e≤1920−7D/2−960/4≤546, contrary to c≥192.

## The case K≠0

On the zero label the inactive word is B itself, with fourth part K. Removing it preserves the moments through degree three in eleven bits since its extension by zero has degree at most seven. The [moment ranks](full704.md#the-residue-side) are 8 and 10, leaving at least twelve points outside this label. Hence it suffices to handle zero-label weights below 28.

By [Kasami–Tokura](cubicfactor.md), the only possibilities are 16 and 24. Their respective fourth parts are volumes on four independent covectors, and products of two independent covectors with a rank-four two-form modulo their span. For the latter the checker takes the 10,795 covector two-spaces in echelon form. In each six-dimensional quotient it lists all 18,228 alternating forms of rank four. For both types the enumeration uses only K, allowing arbitrary lower terms.

For each of the seven other labels take the rank of the dual of

    Γ₃(P_z) + P_z K.

Again this is the sixth part of (1+T_z)B_z. Charge rank plus two for a positive rank. Four nonzero ranks already give sixteen. Whenever this comparison leaves a deficit use the following test on a label of polar rank four with zero sixth part.

If the inactive word vanishes, B_z is supported on T_z=1. Every second difference of B_z along two radical directions is then quadratic or lower and also supported there. A quadratic supported there must be zero or T_z. Indeed T_z is a hyperbolic quadratic of rank four. On any translate of a nonsingular four-space the active set has six points. A nonzero quadratic supported in those six has weight four or six. Weight four would require an affine plane inside the active set, impossible since the six have zero vector sum and the other two would then have zero sum too. Thus each such restriction equals zero or T_z. Its quadratic coefficient is independent of the translate, which gives the assertion.

Consequently the polar of this second difference is zero or P_z. It equals the double contraction of K, since radical directions kill Γ(P_z). The checker tries all pairs of radical directions. A failure forces a nonzero inactive word of degree at most five, adding at least eight. This last test is needed for 457 volumes and 120 weight-24 forms. The combined floor outside the zero label is at least 24 in the first case and 16 in the second. This proves b≥40.
