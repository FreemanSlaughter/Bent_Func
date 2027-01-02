# Degree-nine residues of weight 688 with a zero nine-flat

There are **22 affine classes** of eleven-bit cubic residues of weight 688 that vanish on an affine nine-flat and are nonconstant on every hyperplane. **All nine classes with a nonzero period are excluded** below. For eight of them the exclusion extends to every weight at least 688 obtained by varying the lower terms while preserving that period and the zero flat. The other 13 classes in the classification have no period.

The [representatives](pencil688_checks.txt) use bit masks of monomials, with the low bit first. Run `bash verify_pencil688.sh` here with NumPy 2, GNU C++17 and assertions enabled to reproduce the classification and the calculations for all nine periodic classes.

## Classification

Let m be the smallest weight of the restriction of T to an affine hyperplane. Take a zero nine-flat with equations z=u=0. On its three other translates the words are quadratic or lower, and their sum is affine by expanding T in z and u. Their weights sum to 688, each is at least m, and each is divisible by 16. Thus m≤224. If m<224 the [Kasami–Tokura reduction](cubicfactor.md) gives m=128 or 192 and a zero nine-flat in the minimum section. If m=224 then one of the three weights at the given cut must be 224.

### Minimum 128

Write T=x₁x₂x₃+uG(x,y), with three x bits, seven y bits and G of degree at most two. Use [the completion of pairs](small656lo.md) on u=1. If the pure y polar has rank 2t, shift the t pairs by affine functions of x to clear the corresponding linear and mixed terms. Let V be the affine set where the remaining y coefficients vanish, and h the term in x alone on u=1. That section has weight 560, hence

    2^(7−t) Σ_{x∈V} (−1)^h(x) = −96.

For t=0,1 the required sum is nonintegral. For t=2 it is −3, impossible on an affine set of size 1,2,4 or 8. Thus t=3, V is the entire three-space, and h vanishes at exactly one point. Translate x on u=1 alone to put that point at (1,1,1). This gives a unique model

    A30 = x₁x₂x₃ + u(1+y₁y₂+y₃y₄+y₅y₆).

Its low coordinates are x₁,u,x₂,x₃ followed by y. The [checker](pencil688.py) verifies m=128 and ten essential coordinates.

### Minima 192 and 224

Order the three translates by weight, with the minimum first. The quadratic weight formula leaves exactly these possibilities.

| Weights | Polar ranks |
|---|---|
|192,224,272|4,6,8|
|192,240,256|4,8,4 or 6 or 8|
|224,224,240|6,6,8|

The [enumeration](pencil688.py) applies [the pencil classification at 672](pencil672.md). The first two polars determine the third by addition. On the intersection of their images enumerate the two restrictions of the inverse alternating forms, then complete each to its given symplectic dimension. Witt extension on the two images proves coverage since the changes of basis agree on their intersection. The two nonbalanced first labels are unique up to translation for their polars and weights. The same holds for a nonbalanced third label. These three translations are independent because any assignment on the three nonzero labels extends to an affine function of z,u. At a balanced third label enumerate slopes modulo the third polar image, using one representative outside the sum of the first two images. Translation along a radical direction exchanges the constants.

There are 46 records before merging. Check the actual m by Walsh sums and treat m=128 separately. The span of the nonzero Walsh frequencies certifies the dimension of the quotient by periods. [Signed Walsh matching](check_high640.py) on these quotients gives **16 classes P00–P15 with m=192 and five classes P16–P20 with m=224**. A match is an invertible linear correspondence of all Walsh coefficients with signs changed by a character, equivalent by inversion to affine equivalence. There are eight ten-dimensional quotients and 13 eleven-dimensional ones.

## Periodic classes and the extension to other weights

Use [the degree-nine phase notation](phase576.md). Write D for the even defect, e=3c+4z₁, and S for the cumulative sum of the largest absolute odd-phase Walsh coefficients. At weight w≥688,

    D ≥ 7w/16 + 1 + 3b/4 ≥ 302 + 3b/4,
    144 ≤ e ≤ S(1024+D/2)/32 − 128 − 4D.

On a zero nine-flat write A for the weight of the B section there, dᵢ for the four C weights, and K for the fourth part of that B section. Let Zᵢ and Pᵢ be the residue and phase polars on the four parallel sections, and Gᵢ=Γ(Pᵢ) their phase divided squares. The C sections have fourth parts K+Gᵢ. The [joint costs](phase576.md) bound e for each A from these data.

For A30 take the seven cuts u=0 and ℓ(x)≠ℓ(1,1,1), with ℓ a nonzero linear form. Every inactive point on u=0 lies in four cuts, giving ΣA≤4b. The [phase generator](phase656lo_gen.cpp) gives 1,378 records, 1,188 after the initial spectral test at D=302. Applying the joint costs on these cuts for every admissible D removes all 1,188.

For each periodic P model T, **the same comparison works for every T′=T+L with degree L≤2, weight at least 688, where L vanishes on z=u=0 and ignores the last bit**. Here z,u are the low two coordinates. The last bit t is the period direction. Every such T′ has the same three residue polars, since every monomial of L contains a label variable. In fact **each weight in steps of 32 from 688 through the following endpoint occurs** in this family of residues.

| Models | Half-ranks, sorted | Upper endpoint |
|---|---|---:|
|P01, P02, P08, P11|2,3,4|880|
|P14|2,2,4|912|
|P18, P19, P20|3,3,4|848|

On a nonzero label of half-rank r the possible weights are 256±256/2^r, together with 256 if r<4. These choices can be combined freely. Indeed the linear corrections on any two nonzero labels can be prescribed by adding z and u times linear forms on the other eight core bits. Leave the slope of the rank-eight label determined by the other two, since all its slopes give nonbalanced words. The three constants can be prescribed using z,u,zu. The driver takes all sums of these individual weights. Every resulting word remains nonconstant on every hyperplane since a section of a rank-at-least-four quadratic by one linear equation is nonconstant.

Up to affine terms, the odd phases are exactly

    q(x,t) = T(x) + g(x) + t λ(x),

where x denotes the ten core bits, g is homogeneous quadratic and λ is linear. This family is unchanged by L. Use the [ten-variable orbit method](p672ten.md) with the [same generator](p672ten.cpp). The [driver](check_p688ten.py) checks that every derivative symmetry and every [extra symmetry](p688tenextra.json) preserves the label plane in the dual and fixes the zero label. For derivative symmetries with a nontrivial action on the label plane the translation must fix zero because only the zero label is identically zero. The extra maps were obtained from signed Walsh matching on T, retaining involutory linear parts. The generator checks directly that these maps preserve the reference T. Consequently they permute the allowed T′, even if a particular T′ changes. Shears in t preserve each T′, and odd translations affect only the odd side. The orbit projection keeps products with both indices at least 2 and at least one index above 5, numbering from zero.

The preliminary and joint costs here deliberately use the weaker weight-672 inequalities D≥295+3b/4 and D even, beginning at 296. When t is unused and the phase is bent on the quotient the [pair moment](typeii512.md) is also applied with the weaker bound 30b+9e≤5608. These relaxations are valid throughout the weight range. As in [the 672 calculation](p672ten.md), the upper bound on e decreases by Parseval and fails by D=698 by Cauchy–Schwarz.

### Excluding the surviving phases

The eight P models give 14,711,580 records, 14,164,596 after the preliminary test and 3,324 after the joint costs. P20 already has no survivors at this point. The [driver](check_p688ten.py) reconstructs the entire phase and checks the Walsh histogram and section polar ranks on each survivor. Every survivor has 1,024 magnitudes 64 and the remaining coefficients zero. All four Pᵢ have rank six, and λ is a nonzero linear combination of z,u. Consequently

    3(b+c) + 4z₁ ≤ 1920 − 4·302 = 712,      b+c ≤ 237.

Use the [coupled direction comparison](medium656lo.md) along t. It applies since T′ ignores t and Δₜq=λ. Write β=b−A. If A=0 then K=0 forces all dᵢ≥64.

* If the contraction of K along t vanishes, the derivatives of the sections of B,C are quadratic or lower on eight bits. Apply the stationary comparison over all half-ranks of the zero-label B derivative and the four C derivatives, with each of the three possible slopes. For a nonzero label j with residue half-rank rⱼ the number of inactive quotient points satisfies nⱼ≥128−128/2^rⱼ. Use this smaller value in the stationary bound, which is nondecreasing in each nⱼ. This is the only place the comparison needs the individual residue weights. The lower bound on 3(A+β+c)+4z₁ exceeds 712 in every class.
* Otherwise all five fourth parts have the same nonzero contraction. The moving comparison gives dᵢ≥64 at A=32, dᵢ≥56 at A=48, and dᵢ≥48 at A=56 or 60. Each violates A+c≤237. For A≥64 two C sections of weight 32 would have volume fourth parts sharing the three factors of the common contraction. Their sum would be zero or a volume, whose multiplication rank on linear forms is at most five. The computed ranks for all Gᵢ+Gⱼ with i≠j exceed five. Hence A+c≥64+32+3·48=240, again impossible.

The [transcript](p688ten_checks.txt) lists the cover size, preliminary and section counts, stationary minimum, upper weight endpoint, minimum multiplication rank, and counts excluded. Records in a cover can repeat equivalent phases.
