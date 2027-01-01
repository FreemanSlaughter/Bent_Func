# Rank eight, weight 960, varying quadratic matrices

Use the [rank normalization](allranks.md). Write x for eight coordinates carrying the nondegenerate quadratic T and v for the three unused coordinates. For weight 960, T has 120 active x and 136 inactive. We give a finite comparison also applicable to weight 1088 with those numbers interchanged. Assume the common pure cubic on v vanishes and the two matrices on v are nonconstant.

Write J,F separately as

    a₁v₂v₃ + a₂v₁v₃ + a₃v₁v₂ + L(x)·v + B(x).

Both class maps a are affine with the same linear part of rank d. The vectors L are quadratic or lower and differ by an affine vector. The constant terms B retain the quartic top C, the divided square of the polar of T. We can change the basis of a arbitrarily by duality with the internal matrix space. The resulting linear corrections on v are affine and pose no problem. Write 0,A for zero and nonzero matrices. The classes are parallel (8−d)-flats. The direction of a may be taken to be the first d coordinates, and the two affine images can be taken in their canonical cosets, allowing either image to reach zero, both, or neither. Two distinct cosets avoiding zero occur only at d=1.

## Units and local prices

Charge 28 times the weight of J divided by eight and likewise for F on inactive x. Use also the active sum of 324−X² divided by 32 and the loss 64(16−2ρ), with ρ the mean of (−1)^T Z. By Parseval and the origin, retaining 256 there, the ceiling is

    (68n+15·256−32)/4 = 2992 or 3264

for n=120 or 136 active indices respectively. On active cells use g=(−1)^F and P=(X−2g)/8 modulo two. The estimate

    324−X² ≥ 192P+4(18−gX)

gives six units for each P point. For any one internal frequency with sign magnitude β in each of m chosen active cells, the second term contributes at least 18βm−128√m by Cauchy (the normalized X coefficients have magnitude at most 1/2). This uses the pointwise mean inequality 18−mean(gX) ≥ 18β−|mean(Xχ)|. For the zero frequency replace 128√m by 4m. Indeed if l of the 256 index frequencies there are used by X then at least l/16 is lost in 2ρ by the disjointness of the X,Z coefficients. The sum of the magnitudes is at most 8√(lm), and 8√(lm)−4l≤4m. Use this correction just once, with all the zero-frequency terms together.

At a nonzero matrix the sign has zero mean exactly when

    λ = a·L + a₁a₂a₃

is one, by translation along the radical vector a. Thus J and inactive F each pay seven plus at least seven for λ=1. With λ=0 a wrong constant costs fourteen extra. Active F pays five at λ=0 by the zero-frequency bound with β=1/2. In addition, on an active cell the parity of P over v is

    ℓ(x) + a·L + a₁a₂+a₁a₃+a₂a₃,

where ℓ is affine. The term from X comes from its integer coefficient on the triple divided by eight, affine modulo two by divisibility at orders four and five. In expanding twice the sign, a triple comes from a pair of monomials covering the three coordinates, including pairs of edges sharing an endpoint. Accordingly the parity is λ+K on nonzero matrices and 1+K at zero, for the same affine function K=1+ℓ+a₁+a₂+a₃.

At a zero matrix, let μ=[L≠0]. The J or inactive F price is at least 14μ. Active F pays at least 14(1−μ) by the zero-frequency comparison, in addition to any parity charge. Thus F pays at least fourteen for each discrepancy μ≠T there.

## Finite comparison

Here is the [program](check_mv8.py). Put m=2^(8−d), and let 2r be the rank of T on the common residual direction. Then 4−d≤r≤⌊(8−d)/2⌋. Among the classes, the number on which T has nonzero bias is 2^(2r−8+2d), since the linear term on its residual radical runs over the full dual by nondegeneracy. The nonzero absolute biases are m/2^r, so the total n determines the active counts.

For each nonzero vector c on three bits record the pair (i,j) of residual half-ranks of c·L and c·L+T. These are independent of class and of the choice of J or F. Enumerate all pairs and impose rank triangles for the nonzero triples summing to zero, before and after adding T to any two members. The zero vector has pair (0,r). In numerical order of bit vectors use indices 1,2,3,4,5,6,7. For d=1 sort the two pairs in each of the cosets {2,3} and {4,5}, possible by a basis change. For d=2 sort the three nonzero members of the direction and choose the least label of the outside coset first. For d=3 take the least pair first and second least second, possible by a basis change.

On a class with t active indices, any scalar of pair (i,j) has inactive and active counts p,q satisfying

    p+q=m/2−s m/2^(i+1),   p−q=m/2−t−s' m/2^(j+1),

with s,s' in {−1,0,1}. If i+j=r and both signs are nonzero, their product is the sign of m−2t. This follows by splitting into the complementary polar images and evaluating their biases. Write W(i)=m/2−m/2^(i+1). For the class of nonzero matrix a, J pays an extra 7W(i) at the pair of a. If i=0 and the space of label polars has dimension less than two, we may add 14D where D bounds the weight of the restricted C plus lower terms. Indeed, a nonzero affine λ would already cost 7m/2. Otherwise the optimum constant after writing the paired term as uv is the product of the two corresponding linear coefficients. Its degree-four top vanishes since the two polars are dependent. We take D=0, m/16, m/8 at r=1,2,3 respectively, using the six-coordinate Gram bound for r=3. For F minimize

    7p+5(t−q)+6|q−k|,

where k is the active weight of K. Allow either a separate constant K per class or a nonconstant affine restriction everywhere. In the latter case use the scalar formula for k, also adding the least parity charge on the F zero class. All permutations of the active counts among F classes are allowed.

On the J zero class use at least 28D and at least 14 times the sum of W(i) over the seven projections divided by four. In polar dimension one with nonzero half-rank one, a nonzero affine component would already give 14m/2. Otherwise the same holds unless the label support is a minimum affine flat. In this case at least one whole hyperplane misses it, so on this hyperplane add 28 times the bound D with m halved and r reduced by one.

On the F zero class let H be the polar dimension and u the dimension of the span of the scalar label functions, H≤u≤3. In a basis of u labels each nonzero polar occurs 2^(u−H) times among nonzero projections, and zero polar occurs 2^(u−H)−1 times. To bound the count of μ≠T below take t plus the sum of the minima W(j)−t for p−q over all these projections, divided by 2^(u−1). For u=0 simply take t. Use also the largest lower bound on any individual inactive count, excluding the zero function for the extra affine projections. Minimize over u.

The output gives remaining counts by polar dimension, and at weight 960 prints the lower price, dimension, two zero-class bounds, active count on the F zero class, and sorted lists of rank pairs on nonzero matrices of F, J and on all eight projections including zero. The use of sorting in d=1 must preserve all rank triangles, so the script only normalizes two independent flips there.

## Finishing d≥2 at weight 960

In the following comparisons a class recorded as 0 or Q in a list of polars has residual polar zero or that of T, respectively. We repeatedly use one simple fact. Suppose the matrix part on a subspace is y(b₁u₁+b₂u₂), with b the two class bits. If the label on u is zero on b=0 and affine on each class, and the nonzero matrices have λ=0 everywhere, then this label has form bL with L affine. Indeed within each nonzero class it is a scalar multiple of b. The residual slopes of the label are affine functions of b which vanish at zero and map each nonzero b to a multiple of itself, so the scalar slopes agree on all three nonzero classes. The three scalar constants extend affinely in b. Translating y by L clears the u label. The layer y=1 now contributes at least the matrix baseline, by balance in u for b≠0. The layer y=0 costs in addition at least 14 times the quartic minimum over the index subspace, since an affine shear preserves the quartic top.

**Three directions.** The check leaves only r=1. If the polar dimension is zero then at most 192 remains. The J zero class must have zero label since any affine departure costs at least 16·14. Also λ of J must vanish throughout since it is a cubic or lower on eight bits vanishing on a=0, so a nonzero function costs at least 32·7. The slope of L along each residual direction is a linear map Da of a satisfying a·Da=0. Thus D is alternating. In three dimensions these maps are exactly contraction of the matrix with a fixed vector, as seen on the three elementary alternating matrices. Translating v by a linear map of residual variables therefore clears all such slopes. Now the optimum constant on each class is fixed, interpolating to degree at most three. The cost of wrong constants is at least 14·46, by the [eight-variable bound](../spectral/rank2.md), a contradiction.

Otherwise the polar dimension is one and all nonzero polars are Q. Choose coordinates so that the first label has polar Q and the others zero. At most 88 remains above the comparison. On the J zero class the last two labels vanish since 16·14 exceeds the 112 already counted there by more than 88. On each nonzero class in a₁=0 the affine λ vanishes as well, since 16·7>88. Apply the two-bit fact above to this hyperplane. It gives a price of at least 14·16 above matrix baselines, since T has rank six on the hyperplane. This replaces just 112, impossible.

**Two directions, both images contain zero.** Only r=2 survives. In suitable coordinates a=(a₁,a₂,0) and the first two label polars are Q,0 in both functions. There are three surviving rows. Their lower prices are 2904, 2920, 2960, leaving at most 88, 72, 32 respectively. On the F zero class the number of discrepancies μ≠T is at most six (the third row already counts four). There L₁ must equal T and L₂ must vanish. Otherwise an affine difference or nonzero L₂ would give at least twelve inactive ones by the scalar counts. On each of the two F classes a₁=1 the discrepancy λ+T is affine and costs at least five per point above matrix baseline. The scalar comparison charged zero there, so 32·5 is impossible. More explicitly, the minimum over a constant parity target charges zero on these two classes, and a varying target costs at least six times the minimum active affine count on the zero class. The comparison below justifies using the constant-target bound without a hidden charge.

If K varies within the classes then the two Q cells cost at least 48 each, the other nonzero cell at least 144 rather than 120 or 160, and the zero cell incurs at least 6·8 from parity. Indeed substituting t=24,32 in the scalar comparison with varying K gives respectively 48,72 for a Q cell, and 152,144 for an affine cell. This would add at least 128. Thus the bound used above for the case constant within each class applies.

On the J zero class L₁ has weight 24 and L₂ vanishes. A weight at least 32 for either costs at least 448 compared with 336 in the first two rows or 392 in the last. Thus neither has a slope along the two-dimensional radical of the residual polar, since L₁ is biased and L₂ vanishes.

Match classes with equal a by a translation of x on J. The labels still differ by affine terms. The difference of their slopes along the residual radical on the first two coordinates is therefore fixed, equal to the first slope of T at a=0 and zero in the second coordinate. On a₁=1, λ_F=T and λ=a₁L₁+a₂L₂. Consequently λ_J there has radical slope equal to the slope of T on that class plus its slope at a=0. This is nonzero on both classes by nondegeneracy. Thus each λ_J has weight 32 instead of the 24 charged, adding 2·8·7=112. This is impossible.

**Two directions, one or both images avoid zero.** The sole survivor has J reaching zero, F missing zero, and r=2. Write a=(a₁,a₂,0) for J and a'=(a₁',a₂',1) for F. The third label has polar Q, the first two zero. The allowance above 2800 is 192. On the J zero class either of the first two labels nonzero would have weight at least 32. Since the third label and its sum with that label both have weight at least 24, their union would have size at least 40. This costs 560 rather than 336, impossible.

The two λ have identical degree-three parts, since the class vectors and the labels differ by constant and affine vectors respectively, and the class product in λ is at most quadratic here. If λ_J is nonzero it costs at least 32·7 in place of the three 56 charges already counted. If λ_F+T is nonzero, it costs at least 32·5 in addition. Their sum 384 exceeds 168+192. If just one is nonzero it has degree at most two and costs at least 64·7 or 64·5, respectively. In the latter case the three J charges of 56 remain. Hence λ_J=0 and λ_F=T.

Apply the two-bit fact to J on all indices. The added J price is at least 14·46 in place of 336+168. Apply the same shear to F. Its first two labels are now affine on all indices. At a fixed class the paired term can be written

    (v₁+a₁'v₃)(v₂+a₂'v₃)

with a linear correction in v₃. Thus on inactive indices, where λ_F=0, the optimum constant equals the product of the first two labels. Its discrepancy with B still has top C. On the inactive set it has at least ten ones by [the degree-six Gram bound](allranks.md). The added 140 exceeds the remaining 52. This eliminates d≥2.

## One direction with at least one image missing zero, weight 960

The two pairs with neither image reaching zero fail the check. For the mixed pairs denote by t the index bit giving the two halves. In common coordinates u,v,w the 0A pair has matrix term t uv and AA has u(tv+w). Indeed the two distinct nonzero matrices have sum uv, and the planes of these products meet on a line. We may choose the offset of the AA family at t=0 as uw. We also allow t in the AA formula alone to be complemented by replacing w with w+v, so we can exchange its two radical labels while preserving the 0A matrix. The radical discrepancies λ are respectively L_w on the nonzero half of 0A, and L_v+tL_w on AA with the corresponding convention. In the latter, whenever λ vanishes the optimum constant is L_uL_w. All ranks in this section refer to the seven-dimensional direction of a half. The restriction of the T polar there is denoted Q and has rank six.

Two observations will be useful.

* With a residual label of polar Q paired with any other polar R, the discrepancy of B with their product has degree four with nonzero top. Indeed Q∧R cannot equal the divided square of Q. On the three products of two whole symplectic pairs the sum of coefficients in Q∧R is even, whereas it is odd for the divided square. This gives at least eight discrepancies. When the two polars are dependent the top is unchanged, giving at least sixteen by splitting into two six-spaces. These bounds also apply to the price of an affine λ in J, since if nonzero it costs at least 7·64.
* Multiplying this constant discrepancy by 1+λ for λ of polar Q gives a polynomial on seven bits whose degree-six part is the product of three pairs. Indeed Q∧Q=0. There are at least two ones, each in a cell with λ=0. The same holds for multiplication by 1+T.

**J has 0A, F has AA.** The five rows have price at least 2800. In each the residual polars of L_v,L_w are Q,0 respectively. Thus on each F half λ+T is affine and must vanish, since otherwise it adds at least 5·64. The J nonzero half has λ=0 since an affine departure costs 448, replacing at most 224 already counted. The constant discrepancy on this J half costs at least 112 by the first observation, or 224 in polar dimension one. The latter price was already counted in dimension one.

On the J zero half L_w vanishes. Otherwise it has weight at least 64. In polar dimension one, combining with a component of polar Q would give union at least (64+56+56)/2=88 and price 1232 there. In dimension two, the three nonzero polar components have minimum weights summing to at least 32+48+56=136 as seen in the rows. Together with L_w this gives a union of at least (64+2·136)/4=84, hence price 1176. The matrix baselines are 896+952=1848 and even 1848+112+1176 exceeds the limit.

Thus L_w on F is affine globally. Consequently the constant discrepancy on F with the optimum L_uL_w retains top C and has at least ten inactive ones by the degree-six Gram bound. This adds 140. The total is at least 2856+140 in dimension one and 2800+112+140 in dimension two. Both are impossible.

**J has AA, F has 0A.** In all eleven rows L_w has polar Q. Hence λ_F=T on the nonzero half, since an affine discrepancy adds at least 320. On the row where the two J projections have positive half-ranks one and two only 24 units remain. The residual polars of L_v,L_w then span the full two-dimensional label space. Replacing v,w by themselves plus suitable constant multiples of u clears the residual polar of L_u, preserving both matrices. The F discrepancy with the constant L_uL_v on t=1 has at least two inactive ones by the second observation, costing 28.

In all other rows J has one affine λ and the other has polar Q. In dimension one, the zero F half must have L_u,L_v fixed multiples of T and L_w=T. Indeed modulo the span of the polar Q the labels are affine, and every nonzero affine departure has at least 24 inactive occurrences. The same argument applies to L_w+T. Thus a fixed internal frequency with w coefficient one has sign magnitude one on all n active points of the zero half and magnitude 1/2 on all 120−n on the other half. Put m=n+(120−n)/4. The charge is at least 18m−128√m by weighting the mean inequality on each cell by its sign magnitude and applying Cauchy with these weights. Even for m=72 this exceeds the allowance 136. No frequency charges on those cells were used in the row.

In dimension two the affine J projection adds at least 112 by the first observation. The other adds at least 28 by the second, using the same product L_uL_w. This leaves only the row of price 2800. The F zero half has 56 active indices, has already paid 168, and there are now 52 units to spare. Here L_v has polar zero. Thus on this half L_v=0 and L_w=T, since a nonzero affine departure would have at least 24 inactive points. We may take L_u to have rank two by adding L_w to it if necessary, replacing w by w+u. Its support on this half is an affine five-flat. Indeed its inactive count is at most 15, while at weight 64 or more there would be at least 28 inactive points by the scalar formula at pair (1,2).

Write L_v=tℓ with ℓ affine on all indices in F. Write b,c for the two affine factors of L_u on t=0, extended to the full space. Consider the support of

    G=(1+T)(B+L_uL_v).

Its degree-six part is the product-sum of triples of paired monomials plus the correction from T times bc times tℓ. Off the five-flat t=0, b=c=1 every one costs at least fourteen additional units. On t=1 this uses λ_F=T. On t=0 all three labels vanish at inactive points outside the five-flat. At least four such ones are necessary. In fact G has even weight and xor zero, and the coordinate Gram matrix on its support has the same rows as the uncorrected one on the three forms t,b,c when paired with any linear form. The correction contains all three factors so is killed in degree eight by any one of them. The uncorrected Gram matrix is nonsingular, so the image relative to the five-flat spans the three-dimensional quotient. Its nonzero members sum to zero, requiring at least four. Thus 56 additional units are necessary and the last row fails.
