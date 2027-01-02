# Degree nine through the upper bound 920

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**The auxiliary cubic residue has weight at most 920.** This excludes 928, 936, 944 and 952. At 920 only the even spectrum with rank two, p=512, D=412 and c=100 remains. Joint spectral bounds reduce the last case above 928 to a single spectral type at 944. There a small correction forces an empty nine-flat, where Walsh divisibility contradicts the available energy. At 928 we also use [the two congruences](differences712.md), a derivative-rank obstruction and a test on the exceptional positions. The new inequalities apply to all weights and can also be used as filters before classifying individual residues.

Use the [cubic reduction](../spectral/cubic.md) with the [two corrections](phase576.md). The common cubic part of the residue T and phase q is A. Put r=(−1)^q, ρ=rY₁, G=(9−ρ)/4, c=wt C and e=3c+4z₁. Write D for the even defect, v for the ternary time word with Walsh transform 4Y₁, w for the weight of T and 2k for the rank of Ξ, the dual of the third divided power of A. We use

    D ≥ 1+7w/16+3b/4,    m=wt v=1024+D/2,
    Σρ²=128m,    Σρ=1024+32D+8e,    ΣG(4−G)=e.

Here b is the weight of the even correction on T=0, at least 2k+2 for k>0 by [the affine Gram argument](upper968.md). The weight m is even since hat v(0)=4Y₁(0), so four divides D. Also c is even by degree. The old [upper bound](upper952.md) gives w≤952, with step size eight. When k=0 the sign transforms of q and T agree modulo 32 by the [covering count](../spectral/odd.md). Thus w is 8 modulo 16 for an odd phase spectrum and 0 modulo 16 for an even one in that case.

## Odd spectrum. Localizing both correlations

Suppose the Walsh transform of r is 16 modulo 32. Put h=hat r/16 and let χ be the sign congruent to h modulo four. By [the quadratic digit](nineup.md), χ is a quadratic sign of rank 2k. Put R=2^k and s=r·hat χ·R/2048, with pointwise multiplication. Thus s takes the values 0,±1 with exactly R² nonzero entries. Write t=hχ and j=vχ, so t≡1 mod 4.

The earlier bounds used separate absolute values on the two correlations with χ. We retain **the same signed variable s at each frequency**. Parseval and Walsh inversion give

    Σ t²=16384,    Σρ=4Σtj,    RΣt=128Σs,    RΣj=4Σsρ.

For example RΣj=RΣvχ=RΣhat v·hat χ/2048. These are joint restrictions on the distribution of (s,ρ), even when the values of the cubic phase itself are unknown.

The following bounds hold uniformly. The last two columns also use the lower bounds on c proved below and the first defect inequality.

| k | Inequality | c at least | w at most |
|---:|---|---:|---:|
|0|7D+6c≤3132|76|856|
|1|7D+6c≤3192|94|840|
|2|7D+6c≤3312|94|880|
|3|161D+132c≤78592|94|912|
|4|19D+16c≤9472|96|928|
|5|168D+139c≤81664|96|896|

Here is an exact short certificate for the inequalities. In order of k use the following rows with the initial column as positive denominator. The other nine integers, divided by that denominator, form a vector a indexed from zero.

    56   -63     3   1   -1   -2  -480  2   -8   48
    56   -63     3   1   -1   -2  -240  1   -4   48
    112  -126    6   2   -2   -4  -240  1   -4   96
    5152 -5544 124  88 -116 -176 -1024  1  -32 4224
    8512 -9648 216 144 -136 -224  -512  5  -32 7168
    1344 -1575  48  23  -16  -32   -16  1   -4 1112

The dot product with the first row below is at most zero and with the second at most −2|j|.

    (1,0,ρ²,0,ρ,|s|,128s,4sρ,[ρ=−3 or 5])
    (0,1,−128|j|,t²,−4tj,0,−Rt,−Rj,0)

The [checker](check_upper712.py) verifies each inequality on the 15 possible pairs (ρ,s) and the 192 pairs (t,j), using −128≤t≤128. Summing gives

    D+a₈c ≤ −2048−2048(a₀+a₁)−16384a₃−R²a₅,

as asserted.

## Lower bounds for the odd comparison

At k=0 the divided square of A has no linear factor by the [odd residue argument](../spectral/odd.md). The [stronger rank bound](upper76.md) on the quadratic evaluations gives c≥2(12+26)=76. The same bound applies irrespective of the spectral type when the divided square has no linear factor.

For k>0 use [the nine-flat argument](../spectral/cubic.md), which gives c≥80. Write F for the transform of the indicator C. At nonradical normals a one has |F(a)|≤c−80. If |F(a)|>c−88, the lighter side weighs at most 42 by evenness. Hence the [local implication](upper968.md) makes the derivative of q along h=Ξa constant there. The implication uses only the weight of that side and the nonzero pairing. No nonzero direction is a linear structure of q since its sign spectrum is nowhere zero.

For k≤3, at most three such exceptional normals occur per h by divisibility of the quadratic derivative by the normal after a constant adjustment. Suppose c≤92. Nonexceptional nonradical magnitudes are at most four and all nonradical ones at most twelve. For h nonzero in the image of Ξ every normal with a·h=1 is nonradical. The derivative of C along h is nonzero, since otherwise the local implication on both sides of every normal mapping to h would contradict the three-normal bound. More explicitly, when the derivative vanishes on a side the algebraic part of the implication works **without** any weight assumption. Each h has 2048/4^k>3 preimages. By degree the derivative on the ten-bit quotient has weight at least 32. This weight equals the mean of F² over the 1024 normals with a·h=1, by Parseval.

Average the number of exceptional normals in those 1024 positions over nonzero h in the image. Each such normal occurs for exactly 4^k/2 directions. There are at most 3(4^k−1) exceptional normals in all. Hence

    32·1024 ≤ 16·1024 + (144−16)·3·4^k/2,

which fails even at k=3. This proves c≥94.

For k=4,5 suppose c≤94. The [nonradical-normal count](upper968.md#stronger-bounds-by-spectral-type) applies unchanged. Its proof only uses rank at least eight and the local implication above. At most 256 nonradical magnitudes exceed six and all are at most fourteen. Every nonconstant magnitude is at most 62 since the divided square has no linear factor and every hyperplane weighs at least 16. Indeed if A=zB+R and R^[2]=0 due to a factor z of A^[2], then A^[2]=zBR and A∧A^[2]=zBR∧R=0, contrary to Ξ≠0. There are at most seven nonzero radical normals, so Parseval gives the contradiction

    2048·80 ≤ 94² + 7·62² + 256·14² + (2040−256)·6².

## Even spectrum with 512 odd quotients

Set x=hat r/32, an integer vector, and p=wt(x mod 2). Suppose p=512. Then k=1 and the odd positions are a nine-flat L. We prove the uniform inequality

    84D+65c ≤ 41216.

Let g=x−2v and y=r(8−ρ). As in the [variance comparison](moment688.md), hat g=8y. Modulate r and y by the same character indexed by a point of L, shifting L to a subspace. Partition their domain into four-point fibres parallel to the perpendicular of L. Write r,y for the modulated values on each fibre. Use brackets for the sum of products after subtracting the respective fibre means. With o=[x even], projection and Parseval give the following three identities. The sums on the left are over fibres and those on the right over spectral positions.

    Σ[r,r]=Σ o x²/2,     Σ[y,y]=32Σ o g²,     Σ[y,r]=4Σ o xg.

The third identity exploits a signed correlation outside L in addition to the two separate energies. Indeed subtracting fibre means deletes the components on L, and before shifting the two transforms are 256g and 32x.

On each fibre put e' equal to the sum of G(4−G) on it and c' equal to the number of odd G entries. The following inequalities are pointwise, first on fibres and then on spectral positions.

    14[r,r]−2[y,y]+12[y,r]−284e'+780c' ≤ 0,
    o(−7x²+64g²−48xg)+43(1−o)−71x²+284xv ≤ 256|v|.

The checker tries all 625 ordered lists of G values with each of the three sign patterns up to a common sign and permutation. It also checks all x from −64 to 64 with v=0,±1. Sum both inequalities. The projected terms cancel. Substituting Σx²=4096 and Σxv=128+4D+e gives

    −284e + 780c + 43·512 − 71·4096 + 284(128+4D+e) ≤ 256(1024+D/2).

Division after collecting terms proves the bound.

If w≥936 then D≥414. We also have c≥100. Indeed D+e/4≥414+60>448, so a nonzero linear structure of q is impossible by the [support calculation](upper968.md#the-remaining-rank-two). The proof there excludes c≤92. The [three-direction proof](upper960.md) excludes c=94,96,98. These comparisons require only k=1, the nonzero-derivative condition, and the indicated upper bounds on c. Thus 84D+65c≥84·414+6500>41216.

## Other even spectra above 928

For k>0 and p≥768 the ordinary bound gives e≤1920−7D/2−p/4. When w≥936 even D is at least 414, so c≤92. A linear structure of q would allow at most 1024 nonzero entries of x. The inequality 4|x|≤x²+4−(x mod 2) there gives D+e/4≤480−p/16≤432, impossible. Consequently the proof of c≥94 for k≤3, or the normal count for k=4,5, applies unchanged.

For k=0 the only possible weight above 928 is 944 by divisibility. The next argument also constrains 928.

## The even spectra at k=0

Suppose w≥928. Thus D≥408, or D≥416 when w=944. The possibilities for p are 0, 1024 and 2048. The last contradicts e≥144 immediately by e≤1920−7D/2−p/4. For p=1024 we have e≤236. For p=0 use instead e≤1920−4D. We will exclude p=1024 throughout and p=0 above 928, using a restriction argument for the correction C.

### Empty sections

On an affine flat disjoint from the support of C we have r≡Y₁ mod 8. Consequently the integer coefficients of r of orders four and five are divisible by four and eight respectively on **every affine restriction** in this flat. Indeed the restricted Y₁ is a Walsh sum of signs divided by eight. At order j the character expansion gives a factor 2^j before division, and the j independent conditions leave an even number of signs, as in the [zero indicator argument](../spectral/zero.md).

We claim that **if the restricted cubic part R is nonzero, the phase on this flat uses at most six variables up to affine terms**. We have R^[2]=0 since C vanishes. If R has a linear factor, splitting by that factor gives two quadratics with distinct polar forms but equal divided squares by the order-five congruence. As in [the vanishing correction argument](../spectral/cubic.md#a-nonvanishing-obstruction), both ranks are at most four. If the common divided square is nonzero, both polars use the same four-dimensional space of covectors, namely the factors of that volume. Otherwise each uses at most two covectors. Thus the quadratic terms together use at most four covectors. After removing an affine term the two levels require at most one additional linear covector besides those four and the splitting coordinate, as desired.

In the remaining case R has no linear factor. The same vanishing correction argument shows that at contraction rank at most four it uses at most six variables. There are no quadratic couplings to other variables by the order-five congruence, since such a coupling would either force R to vanish or give a linear factor. It remains to exclude the possible rank-six contraction in that argument.

In paired coordinates after a shear the exceptional form is

    R=z(B₁+B₂+B₃) + K,

where the Bᵢ are products of disjoint pairs of coordinates and every triple of K uses one letter from each of the three pairs. This follows from the kernel of multiplication by B₁+B₂+B₃ as in the cited proof. Write the restricted phase as f+zd, where d is the Boolean quadratic with top B₁+B₂+B₃, and let sᵢ denote the coefficient of Bᵢ in f. Fix any two pairs i,j, setting all remaining coordinates except z to zero. On these four letters f is quadratic or lower. The sign difference between z levels is

    −2d(1−2f),

taking binary lifts. Its coefficient on the four letters is 4(1+sᵢ+sⱼ) modulo eight. Indeed the binary lift of d contributes −2 modulo four in order four from the two disjoint pairs, and the Boolean product df contributes sᵢ+sⱼ. By the order-five congruence this coefficient must vanish modulo eight. But the three equations sᵢ+sⱼ=1 contradict one another on summing.

If R=0 the restricted sign is quadratic. In dimension n≥6 a rank of at least six gives at least 2^(n−6) occurrences of Y₁=r. Indeed partition the flat into nondegenerate six-flats. On any six-flat without such an occurrence one has r≡Y₁+8 mod 16 throughout. This makes all sign Walsh sums on those six bits divisible by sixteen, impossible for a nondegenerate quadratic. To see the divisibility, one can directly sum the restricted Y₁ times a character. Only original Walsh summands matching the character survive and there is an even number of those signs, each contributing ±64/8. Equivalently the order-six coefficient is divisible by sixteen and the lower orders have the required divisibility by the character expansion.

The same calculation gives a useful rule on an empty nine-flat. If z₁<8, then **all Walsh coefficients of r on this flat are multiples of 128**. Indeed we have just proved that up to an affine term the phase uses at most six coordinates, including the quadratic case. Of the eight parallel six-flats obtained by fixing the other three coordinates, one has no occurrences of Y₁=r. Its Walsh coefficients are divisible by sixteen. The restricted signs on all eight are identical up to constant sign, proving the rule.

### The size of C

For c≤84 we first show that C has full affine span. Otherwise take an empty hyperplane on which R is nonzero. Such a choice is always possible. Write M=A^[2]. If the ambient A has a linear factor then M=0, and C has degree at most five. Since c≤84 and c>0 it must be a minimum word of weight 64 by the weight gap. Its affine six-flat support has 31 nonzero constant normals and we can choose one which does not divide A, since the linear factors of a nonzero three-form span at most three dimensions. If A has no linear factor any empty hyperplane works.

Let u and v' denote the two restricted sign transforms divided by 32, with u on the empty hyperplane. By the preceding argument u is supported on at most 64 positions and is even, since a six-bit cubic sign transform is divisible by four and there are four extra bits. The paired entries of x=hat r/32 are signed versions of u±v', so v' is integral. Both sums of squares are 1024. If p=0 then v' is even as well, giving

    max(|u|,|v'|) ≤ |u| + v'²/2.

Since Σ|u|≤256, summing and using Σxv=128+4D+e gives D+e/4≤352, impossible.

If p=1024 then v' has 512 odd positions. The following estimates hold pointwise for even u and integral v'.

    (|u+v'|−1)₊ + (|u−v'|−1)₊ ≤ 2(|u|−1)₊ + (v'²−(v' mod 2))/2,
    (|u|−1)₊ ≤ u²/6 + [u≠0]/3.

Summing the second inequality gives Σ(|u|−1)₊≤192. Since the support of v has size 1024+D/2, the first inequality gives

    D+36 ≤ D+e/4 ≤ (1024+D/2+384+256)/4−32,

impossible for D≥408. Thus C has full affine span.

We obtain c≥76. With no linear factor in M this is the [stronger rank bound](upper76.md). If M=0 we already saw C would be a minimum word without full span. If M has a factor and c<76, its two sections along that normal have degree at most five. Both are minimum words of weight 32 by the weight gap. As in [the upper-end argument](upper968.md) the directions of their two five-flats must be complementary by full span, contradicting the zero divided square of the contraction of M. Indeed the contraction is the sum of the two complementary five-volumes, whereas every contraction of M has the form (i_h A)∧A whose divided square vanishes.

### Finding an empty nine-flat

Continue to suppose c≤84. A nonconstant coefficient of the indicator C exceeds eight in absolute value, since

    2048c > c² + 2047·8²

for 76≤c≤84. Every coefficient is congruent to c modulo four since the hyperplane weights are even by degree. The lighter hyperplane for such a coefficient therefore has at most 36 points.

There is an affine nine-flat in this hyperplane disjoint from C. Suppose instead that the at most 36 points have full affine span in ten coordinates. Write L for the dual four-form of the sixth part of the restriction of C. The eleven affine evaluations on the points are independent and orthogonal to all evaluations of degree at most two, by the degree bound. Pairing the quadratics with themselves gives the pair flattening of L by complementary coefficients. Its rank is therefore at most 36−2·11=14.

It follows that L has a radical direction. Indeed if L is radical-free, take a contraction Q of maximum support dimension s over the algebraic closure as in [the contraction bound](../spectral/odd.md#a-rank-bound-for-contractions). The pair rank is at least 2s by the two cross blocks, so s≤7. But that proof gives 10−s≤dim C(Q)≤2 for s≤6 on the radical-free quotient, and [the seven-dimensional lemma](upper76.md) gives dim C(Q)=1 for s=7. Both are impossible. A nonzero radical over the extension gives a binary one by equality of matrix ranks.

Cutting by that normal gives two nine-dimensional restrictions of degree at most five. If both are nonempty, each must be a minimum word of weight 16 by the weight gap. Two four-flats have affine span of dimension at most nine, again contradicting full span. This proves the assertion.

### Cost of an empty nine-flat

Suppose also z₁<8. Put X=hat r/64, so ΣX²=1024 and ΣXv=64+2D+e/2. The restricted transform on the empty nine-flat consists of the signed sums of X on four-point fibres multiplied by 16. Thus each such sum S is a multiple of eight, and

    Σ S²=512²/16²=1024.

For p=0, X is integral and X²−Xv≥0 pointwise. On every fibre with S nonzero put E equal to the sum of X² on it. Then E≥S²/4≥16, so the sum on that fibre of X²−Xv is at least E−2√E≥E/2. Summing gives

    960−2D−e/2 ≥ 128.

This contradicts D≥408 and e≥3·76. For p=1024, use the pointwise nonnegative slack

    δ=X²−2Xv+|v|−[2X odd]/4.

On a fibre with S nonzero the sum of the first three terms is the sum of (X−v)², hence at least (|S|−4)²/4≥S²/16. The last term costs at most one, so the fibre contributes at least 3S²/64. Thus

    1664−7D/2−e ≥ 48,

again impossible.

For p=1024, e≤236 already gives c≤78 and then z₁≤2. For p=0 and w=944, e≤256 gives c≤84 and then z₁≤7. This proves the weight bound **w≤928**. At w=928 in the k=0 even case we have proved that p=0, D≤412, and either c≥86 or z₁≥8.

## A parity constraint for p=0

When p=0 at **any** weight, write X=hat r/64, an integer vector. Then

    Σ X²=1024,    Σ Xv=64+2D+e/2.

In particular c is divisible by four, as we now show. Write u for the even time word with transform 4Y₀. It has parity 1+v. The parity polynomial of u has degree at most eight, with coefficient at each eight-set equal to the coefficient of A at the complementary triple I. Indeed sum u on the eight-space where the coordinates of I vanish. This is the sum of Y₀/2 over the complementary three-space, which modulo two extracts that coefficient of T. Higher coefficients vanish by the same argument using fewer than three fixed coordinates and the divisibility of hat u by eight.

The binary polynomial X mod 2 has degree at most three by the same Walsh expansion as in [the second digit calculation](nineup.md). Its cubic coefficient at I is the sum of r on the eight-flat with those three coordinates set to one, divided by eight modulo two. The sum ΣXv modulo two thus pairs these cubic coefficients with A. Expand r as a product of factors 1−2N over the distinct monomials N of q before restricting. Only three factors covering the remaining eight coordinates contribute, since two factors cover at most six and terms with four or more factors are multiples of sixteen. None of these three monomials can be the distinguished triple I.

Consequently the pairing counts covers of eleven coordinates by four distinct monomials of q with one cubic distinguished. Four triples covering eleven coordinates contribute four times. A quadratic and three triples must be disjoint and their total count is zero modulo two by A^[3]=0. Thus ΣXv is even and 4 divides e and c.

Thus in the preceding alternative c≥86 can be replaced by c≥88.

## Excluding rank two at 928

At w=928 the only possible spectrum with k=1 is even with p=512. Indeed the odd bound applies, and p≥1024 gives e≤1664−7·412/2<240 since b≥4 forces D≥412. In the case p=512 the same three-direction proof used above gives c≥100. Its argument first requires that q have no linear structure, ensured by D+e/4≥412+60>448. The bound 84D+65c≤41216 now forces D=412, c=100.

### Using the small slack

Let V be the two-dimensional image of Ξ, so V is also the direction of the four-point fibres in the p=512 comparison. The sum of all the slacks in its pointwise inequalities is

    12(41216−84D−65c)=1296.

The following two observations are checked in the same local loops as those inequalities.

* A fibre on which the sign product is positive costs at least 24c' in slack.
* A spectral position costs at least 28(h−|v|), where h=1 on L and h=x²/4 off L.

If the second difference of q along a basis of V is constant, the sign product is the same on all fibres, even after modulation. A positive product would cost at least 24c=2400. For a negative product the sign sums on the fibres all have magnitude two. Projection onto L then gives Σ_L x²=1024. Indeed the sum of squares of the fibre means repeated on the four entries is 512, which equals Σ_L x²/2. Consequently Σh=512+(4096−1024)/4=1280. As wt v=1230 this costs at least 1400. Thus the second difference of q on V is nonconstant, or equivalently the contraction of A by a basis pair of V is nonzero.

### Excluding simple contractions of A

We show that in this situation every nonzero directional contraction of A has rank at least four. The nine-form A^[3] is a volume on the annihilator of V since Ξ has rank two, so its radical is V. A radical direction of A is therefore in V, contrary to the nonzero double contraction.

Suppose i_d A=ab for a nonzero direction d and independent covectors a,b. Use a coordinate z in direction d and write A=zab+R with R on the other ten variables. Then i_d A^[3]=ab R^[2].

First let d belong to V. Complete d to a basis of V and use t as the coordinate along that second direction. The nonzero double contraction allows us to take ab=tℓ after a change of the pair and a shear of t, where ℓ is a nonzero covector on the remaining nine coordinates. Write R=R₀+tP. Thus R₀^[3] is nonzero on those nine coordinates. But tℓ R₀^[2]=0 since d is in the radical of A^[3]. This contradicts the [nine-flat argument](../spectral/cubic.md#stronger-obstruction-from-the-third-divided-power) that R₀^[2] has no linear factor.

Now suppose d is outside V. The contraction ab R^[2] is an eight-volume with all factors annihilating V. In particular a,b annihilate V. Choose z also annihilating V, and complete z,a,b to coordinates with the two V directions among the remaining eight. Write

    R=B+aP+bQ+abℓ

on those eight coordinates. Then B^[2] is the six-volume annihilating V there. The full nine-volume A^[3] is divisible by both a and b. Comparing the terms with only a or only b gives PB^[2]=QB^[2]=0, so neither P nor Q contains a product of the two V coordinates. Nor can B contain both coordinates in a triple. This is exactly the [cubic normal form calculation](../spectral/minimum.md#cubic-normal-form) for a cubic with divided square a six-volume. In brief, split the cubic on the six coordinates into two complementary triples over the algebraic closure. The coefficients of each single V coordinate in B are mixed pairs in this splitting. Their product has bidegree (2,2), so cannot cancel a product of the cubic with a nonzero linear coefficient of the two V coordinates. Thus the latter coefficient vanishes. This again contradicts the nonzero double contraction of A.

It follows that for every nonzero direction the derivative of T on the ten-bit quotient has weight at least 384, by the quadratic weight formula.

### A test using the exceptional positions

Let S be the set counted by b. Let J and Z be the positions where |Y₀|=2 and Y₀=0, respectively. Thus

    412=406+3b/4+|J|/2+|Z|,     |Z|≥1.

The even weight b is four or six. By [the affine Gram argument at 960](upper952.md#the-four-exceptional-points) six is impossible and S is a translate of V. Thus |J|+2|Z|=6. Translate to make S=V.

Put H=hat T/16 for the transform of the indicator T. This is integral since all sign coefficients of T agree modulo 32 and w=928. We have H(0)=58 and ΣH²=7424. On the perpendicular of any nonzero direction the squared sum is at most 7424−4·384=5888. Indeed the squared sum off that perpendicular is four times the weight of the derivative on the ten-bit quotient, by applying Parseval to the differences on the pairs.

As in [the square identity](upper952.md), the transform of

    (Y₀/2)²=16−7T−12·1_S−8·1_J−16·1_Z

is divisible by 64 off the origin. Hence at every frequency, including zero by the above counts,

    H ≡ 3 hat(1_S)/4 + hat(1_J)/2 + hat(1_Z)  mod 4.

Work in the span of S,J,Z, of dimension d≤7. For a frequency on these d coordinates let ψ have value 1 or −1 on residues 1 or 3 respectively, and zero otherwise. Then H²+2ψH is at least 3 on odd residues, 4 on residue two and 0 on residue zero. The inequality also allows either sign of 2 for ψ at residue zero. Write B for these lower bounds. To treat a perpendicular in the d-space, set both ψ and B to zero off that perpendicular. In all cases add 58²−4=3360 to the bound at the full zero frequency.

Put Q=hat ψ in dimension d. By inversion the sum ΣψH on all eleven bits is at most

    E=2^(7−d)( Σ_{x in J} Q(x) + Σ_{x outside S,J,Z} max(0,Q(x)) ).

Indeed T is one on J and zero on S,Z. Thus the corresponding squared sum has lower bound 3360+2^(11−d)ΣB−2E.

The [checker](check_upper712.py) enumerates at most five additional points, each either in the existing span or the next basis vector. In order of |Z|=1,2,3, the full bound excludes 1972,152,20 ordered lists. The perpendicular bounds exclude another 136,16,0. The remaining twelve lists are all of one form. Label points by binary integers, so S={0,1,2,3}, Z={4} and J={i,8,16,28} where i=5,6,7. Now take

    ψ=hat(1_S)/4−hat(1_J)/2+hat(1_Z)

in dimension five. All values are allowed as checked directly. Here E=−256 and the full squared sum is at least 7456>7424. This excludes the last case.

## Finishing w=928

By [the two congruences and strict inequality](differences712.md), the odd k=4 case and the even k=2 case are impossible. At k≥3 in the even case we have p≥896, b≥8 and D≥416. Thus e≤1920−7·416/2−896/4=240 and c≤80. A linear structure is impossible by the same spectral comparison as above, so the stronger lower bound c≥94 applies. The preceding cases therefore leave only k=0, p=0 and D equal to 408 or 412.

### Extending the empty section test to 38 points

Any hyperplane with at most 38 points of C contains an empty nine-flat. We proved this through 36. Suppose the hyperplane has exactly 38 points with full affine span. In the notation of that proof, the pair flattening of the four-form L has rank at most 16. A radical direction is again impossible since the two weights at its levels would have to be at least 16 and could not be strictly between 16 and 24. Thus L is radical-free.

Here we give the precise application of the [two contractions proof](upper76end.md). A maximum-support contraction Q of L over the algebraic closure has support dimension s≥8 by the same centroid argument as for 36. Thus the pair rank bound 2s forces s=8 and rank exactly 16. We have dim C(Q)≥2. Moreover L is dual to the divided square of the restricted cubic since it is the dual of the sixth part on our ten-flat.

These are exactly the hypotheses for [classifying Q and P](upper76end.md#classifying-q-and-p), with L in place of P. The classification eliminates the split case using the divided square. Over the closure the remaining form is

    L=uxbc + uyac + uzab + uaef + vabc.

No selection of a binary hyperplane from an extension is needed here, since L itself is already binary. As in the last two paragraphs of [the binary section step](upper76end.md#finding-a-binary-section), choose a binary direction j for which a(j),u(j) are not both zero. The contraction by j has support dimension eight. Its radical is spanned by j and a pure direction k in the x,y,z,v coordinates. The line of such directions is intrinsic in that radical, being precisely where further choices of contraction direction for L give support dimension at most three. Thus k can be taken binary. In particular the contractions of L by j,j+k,k have support dimensions 8,8,3 and the double contraction by j,k vanishes.

Now the [contradiction on 38 points](upper76end.md#the-contradiction-on-38-points) uses just this one section. The product jk agrees with an affine function on its support since the Gram rank 16 leaves only the eleven affine evaluations in the radical. Its slope lies in the span of j,k by multiplying by j, so one projected cell must be empty. But the three indicator coefficients along j,j+k,k have magnitudes bounded by 2,2,22 by the same rank argument, making every cell nonempty. This proves the extension.

### The two defects

Use the sets S,J,Z and transform H from the rank-two test. Now b=0, since A^[3]=0 gives degree at most eight for (1+T)B, so a positive weight would be at least eight and would force D≥413. Thus S is empty.

If D=408 then |J|+2|Z|=4. Translate to put zero in Z. For J empty the residue formula gives H≡2 modulo four on the perpendicular to the other point of Z. Thus ΣH²≥3360+4·1024=7456>7424. Otherwise put J={a,b}. Then H≡1+(χₐ+χ_b)/2 modulo four, where χ denotes a character. There are 512 residues two and 1024 residues one. The sum of H over the latter positions is 64(T(0)−T(a+b))≤0 by inversion. The same squared-sum estimate gives

    ΣH² ≥ 3360+4·512+3·1024 > 7424.

If D=412 then e≤272, so c≤88 since four divides c. In this range C has an empty nine-flat. For c≤84 we already proved this, and for c=88 Parseval again gives a nonconstant magnitude of at least 12, leaving a side of size at most 38.

For c=76, the [two contractions result](upper76end.md) already rules out full affine span with a factor-free sixth part. A factor is impossible since the two sections have degree at most five and must both be minimum words if their total is below 80. Thus c≥80. By the empty nine-flat cost we need z₁≥8, forcing c=80 and z₁=8.

Every empty nine-flat must contain all eight occurrences of Y₁=r. Indeed the Walsh divisibility and cost argument uses only the occurrences inside the chosen flat. Translate one occurrence to the origin. Then every hyperplane avoiding the origin has at least 40 points of C by the extension just proved. Thus all nonconstant coefficients of the indicator C are nonpositive. They sum to −80 by inversion since C vanishes at the origin. This bounds the full sum of squares by 2·80², less than the required 2048·80. This concludes the proof of **w≤920**.

## A second projection and the remaining type at 920

### A stronger odd bound at rank eight

At k=4 the odd bound strengthens to

    16379D + 13332c ≤ 7978752.

In particular D≤404 and w≤904 since c≥98 by [the congruence for odd spectra](differences712.md) and the nonradical-normal count. The method is to project the signed variables t and j from the first comparison onto the **same** fibres and retain three second moments.

Use all notation from the first comparison, with R=16. The support W of s is an affine eight-flat. Partition the domain of t,j into the 256 fibres along the radical of Ξ, each of size eight. Write T',J' for the two sums on a fibre, V' for the sum of tj, M' for the sum of |j| and A' for the sum of t². Then

    Σ T'²=16384,     Σ T'J'=2Σ_W ρ,     Σ J'²=Σ_W ρ²/16.

Indeed χ restricted to a radical fibre equals a constant sign times the character of any fixed point of W. Thus, up to the same sign on each fibre, T' is the Walsh transform of r on W multiplied by 8/16=1/2. Likewise J' is the transform of rρ there multiplied by 4·8/2048=1/64. The identities follow by Parseval in dimension eight.

Here is a certificate using these three additional rows. Take the following integer vector divided by 2489608.

    −2736342 506616 −254448 331056 −36784 −86868 43434 2026464 −50597 3477 39216 −1216

Its dot product with the first row below is at most zero and with the second at most −2M'.

    (1,0,|s|,s,sρ,ρ,ρ²,[ρ=−3 or 5],0,0,|s|ρ,|s|ρ²)
    (0,1,0,−T'/8,−4J',−4V',−128M',0,A',T'²,−T'J'/2,−16J'²)

Summing gives the announced inequality. The checker verifies the second inequality by keeping at each running pair of sums T',J' the largest possible additive part of the dot product plus 2M'. The other contributions depend only on these two totals. There are 8585 pairs after the eight entries.

### Exceptional positions at 920

At w=920 all odd spectra are therefore excluded. In the even case k=0 is impossible by divisibility. The cases k≥3 have D≥412 and p≥896, giving e≤254, contrary to c≥94. As before D+60>480−p/16 rules out a linear structure and justifies that floor. For k=2 we require p=768 and c≥96 by [the same congruence](differences712.md). Thus D≤408 by the ordinary comparison. For k=1 we require p=512, c≥100 and D≤412 by the joint comparison. In both cases D≥408.

Suppose D=408. Use S,J,Z as above. Then b=4 for k=1 and b=6 for k=2. Indeed

    408=402.5+3b/4+|J|/2+|Z|,

so b≤6, and six is impossible at rank two. Thus |J|+2|Z| is five or two respectively. In the rank-four case S spans four affine dimensions, since its points sum to zero and its affine Gram rank requires dimension at least four. We may therefore take S={0,1,2,4,8,15} in binary integers. In the rank-two case S={0,1,2,3} as before.

Here use H=hat T/8, so H(0)=115 and ΣH²=29440. The square identity now reads

    H ≡ 3 hat(1_S)/2 + hat(1_J) + 2 hat(1_Z)  mod 8.

This also holds at zero by the counts. For a residue h in {1,3,5,7} set ψ=4−h. Then H²+2ψH≥h(8−h). Use d,Q as in the test at 928 with this ψ. The same inversion argument gives

    E=2^(8−d)( Σ_{x in J} Q(x) + Σ_{x outside S,J,Z} max(0,Q(x)) ),
    29440 ≥ 115²+2·115−15+2^(11−d)Σ h(8−h)−2E.

The [checker](check_upper712.py) verifies that all 188 ordered lists at rank two and all 11 at rank four violate this inequality.

Thus at 920 the only remaining parameters have **rank Ξ=2, p=512, D=412 and c=100**. The nonconstant second difference on V and the lower bound of four on all nonzero contraction ranks still apply. The defect formula and the affine Gram argument give b equal to 4, 8 or 10 before the last test below.

### Excluding b=10

Suppose b=10. The affine span of S has dimension d between four and five. Indeed the dimension of the affine evaluations is d+1, and the rank-two Gram matrix gives 2(d+1)−2≤10. In dimension four the complement of S on its span would consist of six points summing to zero with the same Gram rank two. The full four-flat contributes zero to the pairings by degree. This is the excluded six-point case.

In dimension five take an affine basis from S to zero and the five unit vectors. The checker tries the four remaining points in the 26 unused positions, retaining exactly the 80 choices with zero sum for all ten points and coordinate Gram rank two. Each occurs by changing the affine basis of

    S={0,1,2,4,8,16,3,5,6,31}.

This is checked by trying ordered affine bases from this set until all 80 choices have appeared. The defect formula gives |J|+2|Z|=4. The same mod-eight squared-sum bound excludes all 13794 ordered lists when |Z|=1 and all 538 when |Z|=2. The smallest bounds are 30592 and 32640, both above 29440. Thus only **b=4 or 8** remains at 920, with existence undecided here.

Run `python3 check_upper712.py` with assertions enabled for the [arithmetic transcript](upper712_checks.txt). The comparisons at the surviving lower weights are necessary conditions and make no existence assertion.
