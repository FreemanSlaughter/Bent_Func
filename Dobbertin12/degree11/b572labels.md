# Weight 572 when M depends only on the labels

We exclude m=256 and 768 in the [biased notation](b572.md). Normalize M to L or 1+L respectively and use q=Q+j+[e=s]. Thus n=496+32j. Let tₑ=j+[e=s] so that q on each label is Q+tₑ. The special label is 2 and the ordinary labels are 0,1,3.

## Level minima

On a fixed label the fourth parts of F₀ and K are Γ(pol Q). Each has at least ten ones on either Q level by the [Gram bound on the sixth part](../spectral/zero.md) after multiplication by the level indicator. More precisely F₀ has the form

    F₀[e]=A+e₁P+LQ+g+affine,

where g is a common homogeneous quadratic on y. We use the same letter for its polar. For a word A+g+affine, minimizing over affine terms, the [checker](check_b572labels.cpp) verifies the following.

* On Q=1 the minimum is at least 20.
* On Q=0 it is at least 24 except at g=pol P or pol(P+Q). In those cases it is 10, attained only for the word A+P or A+P+Q respectively. Every other choice weighs at least 54 there.

Adding Q has no effect on either minimum because constants are free. The [shared computation](b572.hpp) covers all quadratic parts by the permutations of the three and seven coordinates in the two even subsets defining l, with the appended bits giving parity. They preserve A,P,Q. Exchanging a bit with its appended parity bit substitutes the entire block sum for that bit. The checker verifies preservation and uses exterior products of the transformed coordinate forms to permute the polar masks. It enumerates all 2²⁸ masks by orbits under these generators, finding 15808 representatives. All 512 affine corrections are tried on each label. Throughout the proof changes in the affine terms of the original correction after a permutation are included in these lists.

## Case m=256

We have h≥10 by the Gram bound. Apply (1) in [the biased comparison](b572.md) with the relaxed cost 224(k+10)+Δ. For each g enumerate the three ordinary affine corrections independently, pruning by the sum of their individual minima. The restrictions on these three labels determine k and Δ. To compute Δ take the three signed transforms on the active sets, where affine slopes just shift frequencies. If their entries at a given y frequency are a,b,c then the four magnitudes on the ten-bit space are |a±b±c| since the three labels are affinely independent. The resulting counts are

| n | s | Triples tested | Survivors | Remaining allowance |
|---:|---:|---:|---:|---:|
|496|0,1|122 each|0|—|
|496|2|1900|2|1744|
|496|3|960|0|—|
|528|0,1|11852 each|0|—|
|528|2|318|0|—|
|528|3|6724|2|1696|

Each surviving triple forces d=0. In fact d>0 implies d≥64 since a common cubic in y would cost 32 on each ordinary label, otherwise every nonzero restriction weighs at least 64. With k=44 or 54 respectively, the additional charge 192(d−i) exceeds the remaining allowance. Thus D is L times an affine function. This gives the same y-polar for K as F₀ on label 2 up to pol Q, since the added LR also restricts to Q plus a constant there. The two n=496 triples then require h≥24, which costs too much.

For n=528 and s=3 the checker finds F₀ on the three ordinary active sets equal to A+e₁P up to one simultaneous complement. Indeed the two polars g are zero and pol Q. The added correction in the latter record equals Q+1 on labels 0,1 and Q on label 3, taking value one on all three active sets. This leaves the first test below.

## Case m=768

Only label 2 contributes to U. Its eight-bit transform magnitudes repeat four times, independently of the affine term on that label. The checker finds Δ≥2496. The allowance in (1) is at most 21056, and h≥30, k≥10. If d>0 and D[2] has zero cubic part, d≥64. The left side is then at least

    224·30+32·10+192·64+2496>21056.

If D[2] has nonzero cubic part then d≥32 and H has the same y cubic since D+H is quadratic. Hence W′≥38, and replacing 64 by 32+38 in that bound also fails. Therefore d=0. In particular H has no cubic part in y.

If H vanishes on the ordinary labels its last restriction is affine, so all restrictions of D are affine since D[2]=0. In bounding h below on the ordinary labels we may use the F₀ polar with arbitrary affine terms. For every g, try all affine choices on label 2 and use the corresponding individual minima on the other labels. The condition 224(k+h)+Δ within budget leaves four records, all with n=528, s=2, k+h≥68. On the active part of label 2, F₀ is A+P or A up to a constant. These are covered by the last two tests below.

Otherwise W′≥22 by the [small-cost bound](b572.md). At n=496 the allowance is at most 13120, less than 224·40+2496+192·22. At n=528 with s≠2, label 2 counts on Q=1 and h includes two labels counting on Q=0 and one on Q=1. The restrictions of K now differ from A by quadratics or lower words since D has no y cubic. The level minima therefore give k+h≥60, while the allowance is at most 17984, again impossible.

At n=528 and s=2 all four contributions count on Q=0. Their four polar corrections relative to A sum to zero modulo the line generated by pol Q. Indeed they are those of F₀ with the additional D on the ordinary labels, since K=F₀+1+D on the counted points there. The D polars sum to zero by degree and D[2]=0. Consequently either all four attain the exceptional polar class above, or at least two are outside it. In the latter case k+h≥68, impossible since 224·68+2496+192·22>21056. In the former, any nonminimal affine choice would give at least 54 there. Thus all four weigh ten and F₀ on the active part of label 2 is A+P up to a constant. This is the second test below.

## Simultaneous mask inequality

Use the [two-mask method](b2dual.md), taking account of the actual common modulation χ from [the setup](b572.md). Write

    Uₓ=χ(X₀+X₁),    U_z=χ(Z₀+Z₁),    g=4χ q(1−M)(−1)^F₀.
    Eₓ=512+136q−X₀²−X₁²,        E_z=510−Z₀²−Z₁².

Each pair of unnormalized transforms of Uₓ,U_z is ±1024 and zero in either order by Fourier inversion of the original sign. The character χ shifts both transforms together. Thus for an integer scale a>0 and an integer mask f,

    Σ(agUₓ−fU_z) ≤ Σ max(a |hat g|,|hat f|).

We have Σ(Eₓ+E_z)=136n−2048 by Parseval. At d=0 the [local comparison](aff528.md) yields

    Σ(Eₓ+gUₓ) ≥ 256+224C+112 wt(M on q=0)+144 wt(q on M=0),   C=k+h.

Indeed on q=1,M=0 use the active inequality with the two equal signs. On q=M=1 the two active parities differ by K. The inactive charges are 112 at M=1 and 224 per counted F₀ at M=0, plus 256 for a mandatory zero. These inequalities also apply when m=512.

Minimize aE_z−fU_z pointwise over χZᵢ of magnitude at most 17 with residues (−1)^q₀+4(B+iL) modulo eight. Add these minima to a times the displayed X bound and subtract the transform upper bound. A strict excess over a(136n−2048) excludes the record.

The [mask checker](check_b572dual.py) uses masks obtained by linear programming and rounding. Their entries in each label are indexed by 4p(y₁,y₂)+p(y₃,…,y₈). Only their exact integer values are needed. The first two masks, with a=2, give the following maximum excesses. The sign of the entire g is immaterial.

| m | n | s | F₀ on q=1,M=0 | Lower bound on C | Excess |
|---:|---:|---:|---|---:|---:|
|256|528|3|A+e₁P|64|7520|
|768|528|2|A+P|40|1248|
|768|528|2|A|68|10606|

This excludes m=256 and 768. Run the [level checker](check_b572labels.cpp) compiled with GNU C++17 and assertions enabled. The mask check runs together with the [switching tests](b572switch.md).
