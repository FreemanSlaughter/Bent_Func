# A uniform exclusion on zero nine-flats

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**All 149 affine classes at weight 704 with a zero nine-flat are excluded in degree nine.** Here the residue is an eleven-variable cubic nonconstant on every affine hyperplane, as in the [degree-nine reduction](progress640.md). The classification uses affine equivalence of Boolean functions, without adding output terms.

The main exclusion works **at every weight at least 704**. On the four translates of a zero nine-flat, let the three nonzero labels have polar matrices Z₁,Z₂,Z₃. If these matrices are all nonzero and at least one has rank at least four, the exclusion applies regardless of the remaining terms. It uses a short table of pairs of alternating forms, an integer comparison on four half-ranks and a common radical argument. It requires no orbit enumeration of eleven-variable phases.

Run `bash verify_pencil704.sh` here with NumPy 2, GNU C++17 and assertions enabled. See the [transcript](pencil704_checks.txt) and [model list](pencil704_models.txt). The first integer on each row is the quotient dimension, followed by ANF masks with the lowest bit first. Model numbers start at zero.

## Counting the residues

Write the two labels as z,u, from the low bit. If T vanishes at label 0, each parallel restriction has degree at most two and the four polars sum to zero. Write m for the least weight of a hyperplane section. Each of the other three restrictions has weight at least m and divisible by 16, so m≤224. If m<224 then [Kasami–Tokura](cubicfactor.md) gives m=128 or 192 and a zero nine-flat in that minimum section. If m=224 then one of the three weights at the given cut is 224.

For m=128, use the [completion of pairs](small656lo.md). Write T=x₁x₂x₃+uG(x,y), with seven y coordinates and G quadratic or lower. On u=1 complete the pure y polar into t pairs, clearing their mixed terms by affine shifts. The remaining y coefficients are affine in x. Their common zero set V is nonempty since the weight on u=1 is 576. With h the term in x alone there,

    2^(7−t) Σ_{x∈V} (−1)^h(x) = −128.

The affine changes of x on u=1 are unrestricted, as the translation on u=0 may be chosen separately to fix the active point. Put V in the first k coordinate equations xᵢ=0 and reduce the remaining mixed part to Σ xᵢ y'ᵢ. Shifting the y'ᵢ by affine functions clears every quadratic or lower term in h divisible by these xᵢ. The cubic term in h is always x₁x₂x₃. The sum above and odd weight for h when k=0 give just

| t | k | Weight of h on V |
|---:|---:|---:|
|0|3|1|
|1|0|5|
|1|1|3|
|1|2|2|
|2|1|4|

Each row is one orbit, since on the full three-space all three-point sets are affinely equivalent and in the other cases the complement inside V has size at most one. The [classification program](check_pencil704.py) checks the five representatives.

For m≥192 sort the three weights a≤b≤c and their polar ranks p,q,r, breaking weight ties by rank where needed. The quadratic weight formula and rank triangle inequalities give 19 rows in the program. Enumerate the first two polar images by the [ordered-pair method at 672](pencil672.md). On their intersection enumerate the restrictions of the two inverse symplectic forms, then extend to the given dimensions. Witt extension on each image proves coverage because the isometries agree on the intersection. The zero second polar is handled explicitly. Retain the required rank for the sum.

An arbitrary translation on each of the three nonzero labels extends to an affine function of the two labels. Thus each unbalanced section of prescribed polar and weight has one choice, and balanced slopes are taken modulo the corresponding polar image. For a balanced section a radical translation toggles the constant. Modulo the sum of the polar images, two balanced slopes can both vanish, have just one nonzero, coincide at a nonzero vector, or be independent. Changes on complementary coordinates and shears into the sum of the images put each independent outside slope into a new coordinate. For coincident outside slopes retain the inside part of the second one modulo its polar image. This covers every pair.

The span of the signed Walsh support gives the quotient dimension by periods. The [signed Walsh matcher](equiv672.cpp), with the constant coefficient set to 640 on eleven variables, tests affine equivalence there. Extending a correspondence of frequency bases with signs changed by a character is necessary and sufficient by inversion. The 482 input records give the following counts.

| Minimum | 6 bits | 7 bits | 8 bits | 9 bits | 10 bits | 11 bits | Total |
|---:|---:|---:|---:|---:|---:|---:|---:|
|128|1|2|1|1|0|0|5|
|192|2|11|17|20|23|22|95|
|224|0|0|4|13|15|17|49|

## The four half-ranks

Use the [phase notation and section bounds](phase576.md). The odd phase q differs from T by a word of degree at most two. Denote the even defect by D, the total inactive B weight by b, the weight of B on label 0 by A, the four C weights by dᵢ and their sum by c. With z₁ counting agreements of Y₁ with the phase sign, e=3c+4z₁. Let S be the sum of the k=1024+D/2 largest absolute Walsh coefficients of the phase sign **in units of 32**. At weight at least 704,

    D even,    D≥309+3b/4,    144≤e≤S−128−4D.

The phase polars on the sections are Pᵢ=P₀+Zᵢ with Z₀=0 and P₀+P₁+P₂+P₃=0. Write hᵢ for their half-ranks. The signed section transforms have magnitude vᵢ=2^(4−hᵢ) on 4^hᵢ frequencies and vanish elsewhere. Thus all full transform values in these units are integers. The cubic top has vanishing third divided power since every term meets one of two label coordinates. By the [parity calculation](../spectral/cubic.md), either every value is even or at least 1024 are odd. In the former case S≤2048 by Parseval and 2|x|≤x². In the latter, summing 4s|x|≤x²+4s−(|x| mod 2) with s indicating the k selected values gives S≤1792+D/2. For D>512 this already contradicts the defect inequality. Consequently

    S≤2048,    3(b+c)+4z₁≤684,    b+c≤228.                         (1)

Set L=4Σ4^hᵢ vᵢ, M=Σ4^hᵢ and p equal to the number of half-ranks four. We also have

    S≤L                         for p=0,
    S≤L+k−4M                    for p=1,
    3S≤3L+2k−8M                 for p≥2.

Indeed at each frequency the four values x are the four-point Walsh transform of entries chosen from 0,±vᵢ. Let l be four times the sum of the input magnitudes and n their number of nonzeros. Write U=Σ|x| and V=Σ(|x|−1)₊. The [integer checker](pencil704_bounds.cpp) verifies U≤l, V≤l−4n for p=1 and U+2V≤3l−8n for p≥2 over all 81 choices. Sum using S≤ΣU and S≤k+ΣV.

Let Gᵢ=Γ(Pᵢ) be the divided squares. The quartics on the zero-label B section and the C sections have fourth parts K and K+Gᵢ respectively. For each A, use the individual, zero and translated pair costs from the [nine-flat comparison](phase576.md). For two C labels the lower bound on the translated sum depends on Gᵢ+Gⱼ. The [pair program](check_pencil704_bounds.py) takes its smallest multiplication-rank bound over the ordered polar pairs with half-ranks hᵢ,hⱼ and prescribed half-rank of Zᵢ₊ⱼ, where indices add in the label plane. If both ranks are eight, equal forms cost zero and distinct ones cost at least 32 by [injectivity](../spectral/cubic.md). When their sum has rank at least four the difference of divided squares is factorless. A factor would give identical divided squares on a hyperplane, where both restricted ranks remain at least six. Thus the restricted polars agree, impossible. Kasami–Tokura then gives cost at least 60.

For each allowed A through 124 use the least even D≥309+3A/4. All the resulting upper bounds on e decrease with D, and at 124 the individual comparisons have stabilized. The checker applies the [joint minimum](phase576bounds.cpp) for each of the 625 ordered phase profiles and every realizable rank triangle with largest residue half-rank at least two. **Only 3333 and 2224 up to order pass.** For 2224, even one positive weight on a rank-four label adds at least 96 to the individual floor and exceeds the allowance. Thus the three corresponding Gᵢ equal K. They are nonzero four-volumes, so the three polar images coincide. Their sum cannot have rank eight. This leaves only 3333.

## Independent nonzero label polars

Assume all Zᵢ for i≠0 are nonzero. Then the Pᵢ are distinct rank-six forms, with six-dimensional covector images Wᵢ. Write W for the span of all Wᵢ, equivalently of any three. The pair table in the checker gives the following facts for distinct indices. Here J=Gᵢ+Gⱼ, r₁ is the exterior multiplication rank on linear forms, and the floor is for the weight of any quartic with fourth part J.

* If dim(Wᵢ+Wⱼ)=9 the floor is at least 86. If this dimension is at least eight the floor is at least 72 and r₁=9.
* If r₁≤5 then Wᵢ=Wⱼ and Zᵢ₊ⱼ has rank two. In particular this holds when J is a volume.

We use [rank-six rigidity](class0.md) for a comparison in which one weight is 32 and the other is below 64. Both words ignore the radical of Pᵢ, so their fourth parts are supported on Wᵢ. A weight-48 fourth part has support dimension six and is the product of two factors and a rank-four form. When A=dᵢ=48 the support of K is Wᵢ by the [two-factor argument](pencil672.md). Also Gᵢ cannot be a sum of two volumes. Project onto Wᵢ and take complementary coordinates there. The dual bivector has rank six, whereas two volumes give rank at most four. Consequently whenever dᵢ=32, K has support dimension at least six, since a four-form in at most five coordinates is zero or a volume.

### Producing a common radical

We prove dim W≤8. Write H for its annihilator. A=0 would require c≥256.

* **A=32.** Each dᵢ≥48 by the translation mean. By (1) all four equal 48. The support U of the volume K lies in every Wᵢ. Each Pᵢ projects to a nonzero pair modulo U. Indeed in a basis beginning with U, if the projection vanished the six-dimensional polar could be put in the form 15+26+34 with K=1234, using indices for products. The mixed two columns are independent and shifts of the last two coordinates clear terms meeting the first two. The complementary bivector of Gᵢ+K would then have rank six instead of the required four. The four projected pairs sum to zero. Writing their eight factors as columns of a matrix X gives XΩXᵀ=0 for the standard symplectic matrix Ω of size eight. The row space is totally isotropic, so the projected span has dimension at most four. Thus dim W≤8.
* **Some dᵢ=0.** Only one can vanish, K=Gᵢ, A≥64 and z₁≥8. Thus c≤153. If the other three weights are at least 48, each is at most 56. Their fourth parts are differences J, so each adds at most one dimension to Wᵢ. If one weight is 32 its image equals Wᵢ, and one of the other two weighs at most 60. This gives the stronger dim W≤7 in that case.
* **A≥48 and all dᵢ positive.** At least one dᵢ is 32. If exactly one, all others and A equal 48, so all images equal the support of K. If at least three weigh 32, their images have pairwise span at most seven by the floor of 72. In fact dim W≤7. To see this, write Vᵢ=K+Gᵢ for such volumes. Whenever Wᵢ≠Wⱼ their sum Vᵢ+Vⱼ is neither zero nor a volume, so their factor spaces meet in dimension at most two. The support of this sum contains the factors of both, by contraction in an adapted basis. Thus K is supported on Wᵢ+Wⱼ. If three images spanned eight, all three pair spans would be distinct seven-spaces. Their triple intersection would have dimension five, contradicting the support bound on K.
* **Exactly two weights 32**, say d₀,d₁ after renumbering. Let U=W₀+W₁. If A<64 the support of K forces W₀=W₁ by rigidity. Whenever W₀=W₁, one of d₂,d₃ weighs at most 56 by (1). Its translated sum with the weight-32 word has mean at most 81, so the floor of 86 gives dim W≤8. Otherwise dim U=7, K is supported on U as above, A≥64 and d₂=d₃=48. If dim W=9 then W₂ projects onto both outside coordinates. Contract K+G₂ by two directions annihilating U with independent contractions of P₂. Each resulting three-form is ℓ∧P₂ for the corresponding nonzero covector ℓ. Its support is a five-space in W₂, the kernel there of evaluation at the direction, as is seen in a symplectic basis. The two five-spaces span W₂. The weight-48 top K+G₂ therefore has support W₂. This would put K in U∩W₂ of dimension four, impossible.

### A direction with zero contraction

Let H₀ be the kernel in H of contraction by K. If some direction has nonzero contraction, all five fourth parts share it. A cannot be 32 by the first case. No C weight can vanish. A weight 32 against A below 64 would force zero contraction by rigidity. Thus A≥64 and at least two C weights are 32. Their volumes share the three factors of the nonzero contraction, so their difference is a volume. Three such weights would force all three nonzero Z ranks to be two. Hence exactly two weigh 32, say d₀,d₁, with W₀=W₁, and d₂=d₃=48.

The factor plane of each weight-48 top lies in the three-space of the contraction. Indeed contracting a product abQ with Q of rank four in a direction nonzero on the plane would give a three-form of support dimension five. Thus K+G₀ and K+G₂ have a common factor, giving dim(W₀+W₂)≤7 by the first pair fact. This gives dim H≥2. The three factors common to the two volumes belong to W₀ since they divide the nonzero volume G₀+G₁ supported there. Consequently contraction on H has rank at most one. We have proved **H₀ is nonzero**, and in the case H₀≠H all dᵢ are below 64.

### A linear structure of the phase

For h in H₀ let δᵢ be the constant derivative of q on label i in direction h. The derivatives of C on the eight-dimensional section quotients have degree at most two. Their polars Fᵢ satisfy

    Σ Fᵢ = Σ δᵢ Pᵢ.

This is the [coupled derivative identity](medium656lo.md) with arbitrary label slopes. Take the integer difference in h of Y₁=(−1)^q+4C modulo eight. On a label the sign difference is −2δᵢ+4δᵢq. The two label differences and any two further coordinate differences kill the Y₁ term modulo eight by the fifth-order divisibility. Each Fᵢ of half-rank t>0 forces dᵢ≥128−128/2^t by counting derivative ones.

A nonzero right side therefore requires a dᵢ≥64. With one zero and c≤153 this forces at least one of the remaining weights to equal 32. At most one derivative has positive rank and its half-rank is one. With all weights positive and A≥48, two weights at least 64 would require A+c≥240. A single weight at least 96 would also require A+c≥240. With one weight at least 64 there must be at least two weights 32. Three such weights give dim W≤7 as proved above. With exactly two, (1) forces A=48 and the remaining weight 48. The three images for those two weights 32 and the weight 48 all equal the support of K. Thus dim W=6. In all cases with a nonzero right side there is only one positive derivative half-rank, equal to one, and dim W≤7. The A=32 case has all dᵢ=48.

The right side is linear in h. An odd number of selected Pᵢ gives rank six. An even number gives zero or one of the Zᵢ. Its image therefore has dimension at most one since at least one Zᵢ has rank at least four. If the image is nonzero then H₀=H and dim H≥2 by the preceding arguments. Hence some nonzero h has zero right side. The four Pᵢ are distinct, nonzero and sum to zero, so δ is constant on all labels. Up to a phase sign modulation, q ignores h.

### The final budget

Except when A<64 and all dᵢ=32, the preceding weight lists imply 3(A+c)+4z₁≥560. For a zero dᵢ use A≥64, z₁≥8 and c≥32+32+48 since three partner volumes are impossible. For all positive weights use A+c≥192. In the exceptional list the images all equal the support of K, and the derivative identity gives a constant phase derivative for **every** direction in H of dimension three. Then q uses at most eight bits up to affine terms, contradicting (1) and the spectral requirement by Cauchy–Schwarz.

If two affine Walsh supports of the four sections meet, their intersection contains at least 16 frequencies since dim W≤8. Each costs at least eight units in the triangle bound S≤2048. Indeed at least two of the inputs to the four-point transform have magnitude two and their combined absolute sum is eight below their separate contributions. This would give 3(b+c)+4z₁≤556. Thus the four supports are disjoint, giving exactly 1024 magnitudes 64. The phase quotient by h is bent.

The [odd half of the pair moment](cubicflat.md) now applies even if T varies on h. Specifically, with η=2(480−D−e/4), it gives 18η−16m≥4D−128+c−wt(ΔₕC) on the quotient for a count m≥0. Drop the nonnegative terms 16m and c−wt(ΔₕC). Substitution of D≥309+3b/4 gives

    30b+9e≤5048.

But 9·560+3·32>5048. This proves the uniform exclusion.

## Four models with a zero polar

Only models 97, 98, 147, 148 have a zero polar on a nonzero label. For the first two split on z+u and for the last two split on z. On level zero T is a product of two independent affine functions, as seen directly from the masks. On both levels q and T are quadratic or lower, and the two phase polars sum to a form of rank at least four. Since their restrictions to the nine-flats already have rank six, both ten-variable ranks are six or eight.

On these two levels the C sections are quartic or lower, by the sign expansion, so each positive weight is at least 64. If either polar rank is six then the [two-section triangle bound](cubicfactor.md) gives D+e/4≤16(8+16)−32=352. In that case c≤57, impossible since the [minimum exclusion](../spectral/minimum.md) gives c≥48. Thus both ranks are eight.

There are three zero nine-flats inside level zero, the three lines avoiding the active point in the two affine coordinates. Each inactive point on that level is counted twice. On each flat the four restricted phase ranks are at least six, so A≥32 since A=0 forces c≥256. Hence b≥48. If one whole C level vanishes, each A≥64 by the individual bounds. This gives b≥96. The [ten-variable section costs](cubicfactor.md) give c≥120 by the factorless difference of divided squares and z₁≥40 from the vanishing level, violating (1).

If both levels are positive, c≤180 permits only the weights (64,64), (64,96) or (64,112) up to exchange. The zero charges at weights 64,96,112 are at least 15,12,8 respectively, by the same section costs. This excludes the last two pairs. For (64,64), on each of the three cuts at least one dᵢ≤32, forcing A≥48 and b≥72. Then 3(72+128)+4·30>684. This completes the 149 exclusions.
