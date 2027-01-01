# Below weight 512 in the cubic phase

**Update.** See the [subsequent exclusions](progress.md) for the current status after this step.

Continue the [minimum case](cubicflat.md). The Kasami–Tokura theorem (T. Kasami and N. Tokura, *On the weight structure of Reed–Muller codes*, IEEE Trans. Inform. Theory 16 (1970), 752–759) leaves the following forms for the cubic T of weight strictly between 256 and 512. All displayed variables are independent affine coordinates.

* A sum of two products of three disjoint coordinates, of weight 448.
* T=zR, where R is the sum of k paired products on ten variables, 2≤k≤5. Here w=wt T=512−512/2ᵏ.

This note addresses the second form. **The weights 480 and 496 are excluded entirely. At 384 and in the second form at 448 both quadratic phases on z slices must have rank eight and disjoint affine Walsh supports. At 448 their radicals must intersect in dimension exactly one.** The first form at 448 is separate.

## Slicing and correlation

The two restrictions of q are quadratics with polars U,V and U+V equal to the polar of R. Order their half-ranks i≥j, independently of which z slice comes first. Then i−j≤k≤i+j. Let A be B on z=0 and let the two C sections correspond to U,V, using [the previous definitions](cubicflat.md). Write a,d,e for the respective weights, and c=d+e. They are ten-bit quartics or lower. The fourth part of A plus either C section is the divided square of the corresponding polar, unchanged after translating either section. This follows from the common fourth coefficients modulo eight, since T vanishes on z=0. Apply the [rank-ten](cubicplanes.md) and [rank-eight](cubicflat.md) pair rules. For smaller half-ranks 0,1,2,3 use the mean a+d−ad/512 or a+e−ae/512 with respective minima 0,0,64,128 from the four- and six-variable restrictions. Each weight is a multiple of four and, if below 128, is 0,64,96,112 or 120 by Kasami–Tokura.

The defects obey

    d₀≥1+7w/16+3a/4,    d₁≥3c/4+z₁,    d₀+d₁=Σ v hat(r)/128−32,

where z₁ counts Y₁=r and v has 1024+d₀/2 nonzero entries. The last identity and the support count are derived [here](../spectral/cubic.md). The absolute transform of r is obtained by taking sums and differences of the two section transforms, of absolute magnitudes 1024/2ⁱ and 1024/2ʲ on affine spaces of sizes 4ⁱ and 4ʲ.

For i≤4 this gives d₀+d₁≤16(2ⁱ+2ʲ)−32. At i=j=4 if the two affine supports meet, their intersection has size at least 64 and the bound improves by 64, since each overlap replaces four contributions of 64 by just one of 128. If the supports coincide the bound is 224. At i=j=5 there is exactly one contribution of 64 at each ten-bit position, giving the bound 480. For i=5>j, start with 32 per occupied position and add the excess on both entries of each pair above the smaller support. The sum of excesses is 2·4ʲ(1024/2ʲ−32), giving

    7d₀/8+d₁ ≤ 224+16·2ʲ−4ʲ/2.

## Extra costs of small sections

On any affine flat where a C section vanishes, the [zero indicator argument](../spectral/zero.md) gives 1,10,66 occurrences of Y₁=r as respective lower bounds on a nonsingular flat of dimension 6,8,10. If a whole section vanishes, this gives 16,40,66 for ranks 6,8,10 by fixing radical coordinates.

A section of weight 64,96,112 has at least 4,2,1 common independent affine factors respectively by Kasami–Tokura. With h such factors, take the 2ʰ−1 hyperplanes where a nontrivial linear combination of the factors differs from its value on the support. Each such hyperplane has rank at least six for a rank-eight section and eight for a rank-ten section, so supplies at least 8 and 20 zeros respectively. Each point is counted at most 2^(h−1) times. Add the two section bounds, rounding up individually.

For i≥4 the fourth part J=Γ(U)+Γ(V) of the sum of the C sections has no linear factor. Indeed such a factor would give equal divided squares on a hyperplane. The restriction of U has rank at least six and so is determined by its divided square, as shown in [the cubic reduction](../spectral/cubic.md). Thus U+V would vanish on that hyperplane despite having rank at least four. Consequently all translated sums of the two C sections have weight at least 120 by the small-weight classification, so c−de/512≥120.

## Common radicals

The [integer check](check_cubicfactor.py) now leaves only i=j=4. Denote the dimension of the common radical by s. Then s≤min(2,10−2k). If the two Walsh supports are disjoint then s≥1, since the directions of these supports are the annihilators of the two radicals. When s=2 they are parallel. In that case coincident supports would give d₀+d₁≤224, impossible since d₀≥169 and c≥120.

If s<2 we can also exclude the pairs (d,e)=(64,64),(0,120), allowing exchange. Indeed the radical of J is exactly the common radical. Contracting Γ(U) at a vector outside its radical gives ℓ∧U with ℓ the corresponding nonzero contraction of U. Its unique linear factor is ℓ, since modulo ℓ the form U still has rank six and has no linear factor. Thus equality of nonzero contractions forces the same ℓ and then ℓ∧(U+V)=0, impossible. So J needs more than eight supporting coordinates. Two minimum words use at most eight in total. A weight-120 word with no linear factor in its fourth part is a sum of two products on disjoint four-coordinate sets, again using only eight.

Still for s<2 suppose (d,e)=(64,96) and the comparison (a,d) is light, in the terminology of [the rank-eight test](cubicflat.md). Then the first section is invariant along the radical of U. In a direction there outside the radical of V, the contraction of the fourth part of the second section therefore equals ℓ∧V. This needs seven supporting coordinates since V modulo ℓ has rank six. But the fourth part of a weight-96 word uses at most six, a contradiction.

## Two common radical directions

For s=2 with disjoint supports normalize q by an affine term. Of the two common radical coordinates one now occurs as a partner of z, and the other, say h, occurs nowhere in q. This follows since the restrictions of the two linear parts to the common radical are distinct. The sign r on the ten coordinates other than h is bent by summing first over the partner of z and then using the rank-eight quadratic on the quotient. Also T ignores h.

Take D=ΔₕB and E=ΔₕC. Both are cubic or lower, and D+E has degree at most two. Indeed no higher terms in the lifts of q or T involve h, and the fourth terms of the two Y words agree modulo eight. Put H=T+D on the ten-bit quotient. Repeating the [support moment](cubicflat.md) with 7w/16 replacing 112 and b≥a gives

    17368−35w/2−30a−27c−36z₁ ≥ c−wt E + wt H.

Here we used the weaker coefficient one on H even at active positions and dropped the nonnegative terms involving j and z₀−1. The word H+E differs from T by a quadratic. Its derivative in z has rank 2k on nine bits and hence weight at least 256−256/2ᵏ=w/2. Counting pairs along z shows wt H+wt E≥w/2. Thus the right hand side is at least max(0,w/2−c), since wt E≤c. If both comparisons are light then both C sections ignore h, so E=0 and the lower bound improves to c+w/2.

The checker loops over i,j,k, the support intersection flag, and the three section weights. All weights are bounded by the respective defect inequality, using the smaller of the two defect multipliers for a common upper limit. For i=j the two C weights are ordered. It applies the common radical tests for each possible s. The only remaining rows, counting triples of section weights, are as follows.

| w | s | Number | Walsh supports |
|---:|---:|---:|---|
|384|1|410|disjoint|
|384|2|30|disjoint|
|448|1|19|disjoint|

Run [the checker](check_cubicfactor.py) with both earlier cubic checkers in the same directory and assertions enabled.
