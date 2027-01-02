# A uniform defect bound and the exclusion of 912 at zero rank

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Use the [joint comparison notation](upper712.md), with D the even defect, c the weight of C and e=3c+4z₁. For the **even spectrum with Ξ=0** the following bounds hold.

* **D≤404 at every weight.** Equality requires p=0 and c=100. In the equality case no nine-flat is disjoint from C, and the common cubic part A does not vanish on any nine-dimensional direction. Its divided square has no linear factor. Every nonzero contraction of A has rank at least four.
* **Weight 912 is impossible.** The defect would have to be 400 or 404. We exclude both by the exceptional positions of the even half.

The uniform argument first reduces D≥404 to c in {92,96,100}. A quadratic digit of the indicator transform excludes 92. At 96 the same digit forces an empty eight-flat. The seven parallel sections then give four products of alternating forms with pairwise disjoint factor spaces, forcing a forbidden low-rank contraction. This part of the proof uses no enumeration. The weight-specific argument uses a finite comparison at D=404 and includes a separate test at D=408 for independent verification.

## Initial bounds

For D≥404, [the spectral estimates](../spectral/cubic.md) leave p=0 or 1024, with respective bounds e≤304 or 250. In the latter case c≤80 by the [congruence for even spectra](differences712.md). In either case c≤100.

The argument for [the size of C](upper712.md#the-size-of-c) still gives full affine span and c≥76. Here are the details needed to extend it. For an empty hyperplane with nonzero restricted cubic, its bounds give D+e/4≤352 when p=0, or

    D+36 ≤ (1024+D/2+384+256)/4−32

when p=1024, both impossible. If every empty hyperplane has zero restricted cubic, A has a factor, so C has degree at most five. Its minimum weight 64 would give a six-flat with 31 constant nonzero normals, some not dividing A. At any higher weight the [weight gap](cubicfactor.md) gives c≥96, so z₁≤4. The [empty section argument](upper712.md#empty-sections) then makes the restricted quadratic rank at most four. The same sparse spectrum bounds apply. Full span follows. The proof of c≥76 in the cited size argument only requires this span. Also c=76 is impossible by [the two contractions proof](upper76end.md) when the sixth part has no factor, and with a factor two nonempty degree-five sections would weigh either 64 or at least 80. Thus c≥80.

If p=1024, then c=80 and z₁≤2. There is an empty nine-flat by [the light hyperplane argument](upper712.md#finding-an-empty-nine-flat). This requires 1664−7D/2−e≥48 by [the empty section cost](upper712.md#cost-of-an-empty-nine-flat), whereas the left side is at most ten. Hence p=0. Put X=hat r/64 and

    L=Σ(X²−Xv)=960−2D−e/2 ≤ 32.

All summands are nonnegative integers. Every empty nine-flat must contain at least eight occurrences of Y₁=r by the same empty section cost, since otherwise L≥128.

## Counting empty nine-flats

Suppose E is an empty nine-flat. Its eight required occurrences give c≤88. The three hyperplanes through E partition the support of C between them. Take one, H, with the fewest points of C. Their number is nonzero by full span and at most 28 by evenness. The restriction to H belongs to RM(6,10). By [Kasami–Tokura](cubicfactor.md) the possible weights are 16,24,28. In the first case the support is a four-flat. In the second it is a symmetric difference of two four-flats meeting in a plane. At 28 the two four-flats can meet in a line, or the word can be a product of four affine factors with a quadratic on six coordinates. Thus the codimension t of the affine span in H is at least three, and at least four if c=80 (when the weight is at most 26).

There are 2^t−1 nine-flats in H obtained by choosing the side opposite this span for each nonzero normal that is constant on the span. Each contains at least eight occurrences, and a point occurs in at most 2^(t−1) of these flats. Therefore

    z₁ ≥ 16−16/2^t.

This excludes c≥84 since z₁≤13 there. Thus c=80, z₁≥15 and L≤2.

## The spectral cost even when the empty flat contains many occurrences

On E the phase cannot be quadratic. Otherwise on every parallel nine-flat the correction C has degree at most four, by [integer expansion](moment688.md). At least three parallel sections must be nonempty by full span, each of weight at least 32. This contradicts c=80. By the [restriction theorem](upper712.md#empty-sections), choose affine coordinates so that E is given by two zero labels and its sign r is a six-variable sign R repeated on the other three bits. We can remove an affine phase by modulating Y₁ by the same sign, so rY₁ and C do not change.

Every Walsh coefficient of R is divisible by eight. Indeed its integer multilinear coefficients of orders three, four and five are divisible by two, four and eight respectively, and all higher orders by eight, since r≡Y₁ modulo eight there. Thus all five-variable sign sums on coordinate sections are divisible by eight by summing each monomial. This remains true after modulation by any character, since multiplication by a factor 1−2x raises the required divisibility with the order. Taking differences across adjacent frequencies shows that all six-bit Walsh coefficients agree modulo sixteen. If these are multiples of sixteen we have the previous empty section contradiction: the nine-bit transform is divisible by 128 and L≥128. Otherwise all magnitudes equal eight by Parseval. Write s=hat R/8.

In the full eleven-bit transform, at each six-bit frequency a with zero frequency on the three free bits, the sum of X over the four label frequencies is 4s(a). Define

    g(a) = 4 − s(a) Σ v,

where the sum uses those four positions. Then g≥0 and Σg≤L. Indeed replace X,v in this fibre by x=s(a)X, j=s(a)v. Since Σx=4,

    Σ(x²−xj) − g(a) = Σ(x−1)(x−j) ≥ 0.

For a six-bit point y let U(y) be the sum of ρ=rY₁ over its eight points in E. By Walsh inversion and Y₁=hat v/4,

    U(y) = 64 − 2 R(y) hat(sg)(y).

Whenever none of these eight points contributes to z₁, its eight values of ρ belong to {−7,9}. Their sum is eight modulo sixteen. Thus |hat(sg)(y)|≥4 on at least 64−z₁≥48 points, contradicting Σg≤2. This rules out E.

It now follows from [the hyperplane test through 38 points](upper712.md#extending-the-empty-section-test-to-38-points) that every hyperplane contains at least 40 points of C. A nonconstant indicator coefficient has magnitude at least twelve by Parseval and divisibility by four, hence c≥92. The estimate D+3c/4≤480 gives D≤408 by divisibility. If A^[2] had a factor the two sections along that factor would have degree at most five, each weighing at least 48 by the gap. But at least one of them would then have weight 48 since c≤100. Its support is the symmetric difference of two five-flats meeting in a three-flat, hence cannot span ten dimensions. This would give an empty nine-flat.

## Removing all radical directions

If A vanished on a nine-dimensional direction, the four parallel restrictions of C would be quartic or lower. All would be nonempty, forcing c≥128. In particular A cannot have a linear factor.

If A has a radical direction, take its coordinate t and write the phase as q=f(x)+tλ(x) up to affine terms, with λ linear on the remaining ten bits. As in the [ten-coordinate calculation](cap_h10_688.md), the binary difference F of C along t on the quotient has degree at most four with fourth part λ∧A, and weight at most c. For λ=0 this forces F=0 since a nonzero cubic weighs at least 128. But then the [paired energy inequality](cap_h10_688.md#zero-slope-and-a-paired-energy-bound), whose derivation uses only the zero slope and equal corrections, gives 280D+192c+252z₁≤121856, already impossible.

For λ nonzero the fourth part λ∧A is nonzero. The two restrictions of F to λ levels are cubic or lower. Their total weight is at most 100, so one vanishes and the other weighs 64 or 96. Its cubic part is the restriction of A to the nine-dimensional kernel of λ on x, by comparing the coefficient of λ. At both weights this cubic has a linear factor by Kasami–Tokura. Thus A vanishes on an eight-dimensional direction on x. Adjoining the radical direction gives the forbidden nine-dimensional direction.

## The weight 912

Here D≥400. If D=400 the [defect formula](phase576.md) forces b=0, J empty and a single zero, which we put at the origin. For H=hat T/16 the [square identity](upper952.md) gives H≡1 modulo four everywhere, since H(0)=57. Thus H²+2H≥3, with an excess of 3360 at zero. Summing gives 7296≥3·2048+3360 since T vanishes at zero, a contradiction. This proves D≥404.

## Excluding every rank-two contraction

Suppose that contraction along z gives a nonzero simple pair ab. In adapted coordinates write A=zab+R, with R independent of z. Put R₀=R restricted to the eight coordinates other than a,b,z. Then R₀^[2]=0 by taking the z coefficient of A^[3]=0. Also R₀≠0 by the nine-dimensional nonvanishing just proved.

Use the four nine-flats obtained by fixing a,b. On each of them the cubic part is R₀, so C has degree at most five, with weight at least 16. Call a section light when its weight is below 32. By [Kasami–Tokura](cubicfactor.md) its weight is 16,24,28 or 30. Let Pᵢ be the space of linear forms on these nine coordinates that are constant on the support of a light section. This is exactly the space of linear factors of its fifth part. To see this, the minimum case is a five-volume. In the other cases the fifth part is the product of 5−j common letters and a sum of two disjoint j-volumes for j=2,3,4, or the product of three letters and a quadratic of rank at least four. These are the leading forms in the two low-weight families. In the quotient by the common letters there is no further linear factor, and the common letters come from affine equations on the support.

Thus dim Pᵢ is five at 16, three at 24 and at least two at 28. For any two light sections Pᵢ and Pⱼ intersect trivially. Otherwise a common equation can be adjusted by an affine function of the labels to vanish on both supports. The two sections together form a hyperplane, so this would give an empty nine-flat.

Take the difference along z on each of the four sections. The four resulting words on eight bits have a common fourth part Ω, since the fifth part on the ten-bit quotient before fixing a,b is abR₀ and the other terms have degree at most four. Their binary sum has third part R₀. On a light section, Ω is the contraction by z of the fifth part there. If Ω≠0 its factors include all the elements of Pᵢ annihilating z.

If some section weighs 16, then Ω≠0 would be a four-volume with all four factors in Pᵢ. Some other section weighs at most 28, since 16+3·30>100. This gives a further factor from its disjoint Pⱼ, impossible. If there is no 16 then at least two sections weigh 24 since 24+3·28>100. Their fifth parts are products of three letters and rank-four pairs. If z acts nontrivially on the common three letters in either section, contraction leaves exactly two factors. Indeed, choose a basis of the three letters with only the first nonzero at z and choose the paired covectors to vanish there by adjusting by the first letter. Then the other section cannot supply two disjoint factors. If z annihilates both three-spaces then Ω would have six independent factors. Thus Ω=0 in all cases.

The four differences now have degree at most three and each costs at most the original section weight. A nonzero one costs at least 32. There cannot be two since the two other sections together weigh at least 40. There is consequently just one nonzero difference. The other three sections contribute at least 16+24+24, since no two can weigh 16. Thus the nonzero difference weighs at most 36 and has third part R₀. Hence R₀ is a simple volume by the minimum and gap on eight bits. On the three light sections the fifth parts are now all divisible by this same volume. Indeed in coordinates making the cubic part a single monomial, every fifth-degree contribution is its product with a quadratic term. This contradicts the disjointness of the Pᵢ. The rank-two contraction is excluded.

## The exceptional sets at D=404, w=912

The word (1+T)B has degree at most eight and hence b=0 since eight points would force D≥406. In the [square identity](upper712.md#a-test-using-the-exceptional-positions), J counts positions of magnitude two and Z the zeros of Y₀. Thus |J|+2|Z|=10 and

    H ≡ hat(1_J)/2 + hat(1_Z) mod 4,       H=hat T/16,     H(0)=57.

Let λ be the binary sum of J. H is odd on λ perpendicular and even elsewhere. For λ nonzero let n be the weight of the derivative of T along λ on the ten-bit quotient. It belongs to {384,448,480,496,512,528,544,576,640} by the contraction bound and the quadratic weight formula. Let t count frequencies with H equal to two modulo four. Then t≤n by the sum of squares off the perpendicular, which equals 4n.

Let ψ be the sign congruent to H modulo four on the odd part, and zero elsewhere. There H²+2ψH≥3 with excess 3360 at zero. As at 928, work in the span of J and Z of dimension d after translating a point of Z to the origin. With Q the transform of ψ on d bits, the necessary inequality is

    7296−4n ≥ 3360 + 3·#{H odd} − 2E,
    E = 2^(7−d)(Σ_{x in J} Q(x) + Σ_{x outside J,Z} max(0,Q(x))).

If λ=0 use n=0. Run `python3 check_zero912.py` for the [finite comparison](zero912_checks.txt). The [checker](check_zero912.py) appends each exceptional point either inside the current span or as the next basis vector. It excludes λ=0 and leaves only |Z|=1, t=448 and n equal to 448 or 480. The counts refer to ordered lists with possible repetitions up to affine equivalence.

**The last energy comparison.** For every remaining list the checker verifies d=7, all Q values equal to ±8 with 72 positives, and the positive set has a quadratic indicator f by the binary Möbius transform. Since Q(0)=8 and T(0)=0, T on this seven-space differs from f. Their difference has degree at most three and therefore weight at least 16. Hence the actual correlation ΣψH equals 8 times 72 minus 8 times this distance, at most 448. Substituting this improved upper bound for E gives

    7296−4·448 ≥ 3360+3072−2·448,

which is false. Thus D=404 is impossible at w=912. Only D=408, c in {92,96}, and b in {0,8} remain. Indeed b≤10 and the inactive support word has degree at most eight and hence minimum weight eight and next weight twelve.

## The inactive word at D=408, w=912

If b=8 the support S of (1+T)B is a three-flat by the minimum case. Translate it to the span of the first three coordinate vectors. Now |J|+2|Z|=6 and

    H ≡ 3 hat(1_S)/4 + hat(1_J)/2 + hat(1_Z) mod 4.

The first summand is even everywhere, so the preceding parity calculation and energy test apply with the same λ. The upper bound E now omits the points of S from its second sum since T vanishes there. The same checker starts with the whole three-space and appends J,Z as before, finding no admissible pair. Thus b=0 and |J|+2|Z|=18.

## A quadratic digit excludes c=92 at all weights

More generally, let C be **any** degree-at-most-six indicator on eleven bits whose support meets each affine hyperplane in at least 40 points. Then c cannot be 92.

Suppose otherwise, and set F=hat C. For every nonzero frequency |F|≤12. On the support of C all intersections of at most four coordinate conditions have even size by degree. In particular, in the expansion of F as an integer multilinear polynomial in the frequency coordinates, a monomial of degree j from one through four has coefficient divisible by 2^(j+1), by expanding the character. This proves that F is divisible by four and the parity of F/4 is 1+λ·a at frequency a for some λ. On the odd locus let ψ equal the sign congruent to F/4 modulo four, and elsewhere set ψ to zero. The sign on this subspace is quadratic. Indeed after dividing by four the coefficients above degree two vanish modulo four, and the second bit of a sum of linear bits is a quadratic by counting pairs.

If λ=0 the 2047 nonconstant magnitudes are four or twelve. By Parseval exactly 1150 are twelve. Hence

    Σ ψF = 4(−23 + 2047 − 4·1150) = −10304.

If λ is nonzero the 1024 even positions have magnitude at most eight. Hence at least

    (2048·92 − 92² − 1024·64 − 1023·16)/128 = 766

of the 1023 nonconstant odd positions have magnitude twelve. Thus Σ ψF≤4(−23+1023−4·766)=−8256.

Both are impossible. Write d for the dimension of the odd subspace and 2j for the rank of its quadratic. The transform of ψ is supported on an affine flat W of size 2^(11−d+2j), with nonzero magnitudes 2^(d−j). Its sum is −2048 since ψ(0)=−1. Therefore the number of negatives on W is (|W|+2^(11−d+j))/2. A proper W contains at most 52 points of C by the hyperplane bound. In the table each entry bounds −Σ ψF by summing hat ψ on the support of C, using the smaller of the count of negatives and this support bound (92 if W is the whole space).

| d \ j | 0 | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|---:|
|11|2048|3072|5120|9216|6656|5888|
|10|2048|3072|5120|6656|3328|2944|

This proves the exclusion. In particular at w=912, D=408 forces c=96, z₁=0 and L=0. Then X is ternary and v agrees with X on its support.

## Why c=96 requires an empty eight-flat

Assume D≥404 throughout the rest of the argument. Suppose c=96. First suppose there is no empty eight-flat. Every nine-flat then contains at least 20 points, since the ten affine evaluations on its support are independent and pairwise orthogonal by degree. Each hyperplane therefore contains at least 40 points. Equality would force all its cuts into parallel nine-flats to have equal counts, contradicting Walsh inversion. Thus the minimum is at least 42 by evenness, and |F|≤12 off zero.

Apply the same quadratic digit argument, now with the odd locus λ·a=1. It cannot be empty by Parseval. Among its 1024 positions the number of magnitudes twelve is at least

    (2048·96 − 96² − 1023·64 − 1024·16)/128 = 824.5.

Hence −Σ ψF ≥ 4(4·825−1024)=9104. This time half the nonzero entries of hat ψ are negative since ψ(0)=0. For j≤3 their total absolute mass is at most 1024·2^j≤8192. For j≥4 every magnitude is at most 64, giving a bound 64·96=6144. This proves that an empty eight-flat exists.

## The seven parallel sections

Take the empty eight-flat at label zero in three label coordinates. Denote the remaining section weights by mᵢ, indexed by the seven nonzero labels. Each line of the Fano plane (three nonzero labels in a two-space) has total weight at least 40, since adding the empty section gives a hyperplane. The seven excesses above 40 sum to 3·96−7·40=8. On the three lines through i their sum is 96+2mᵢ−120, so 12≤mᵢ≤16. Every mᵢ is even. At least one must be twelve since 7·14>96.

On the common eight-dimensional direction let K be the restriction of A. Its divided square vanishes since the zero section is empty. Every parallel section of C therefore has degree at most five. Write Pᵢ for the two-form on the eight coordinates obtained by contracting A by label i and restricting to these coordinates, using a fixed linear choice of label representatives. The fifth part of each section is

    Dᵢ = K ∧ Pᵢ.

Indeed the common fifth part at label zero vanishes, and the terms of the sixth part A^[2] linear in the labels give exactly this expression. In particular K is nonzero by the section of weight twelve.

For a nonzero eight-bit frequency n let fᵢ(n) be the indicator transform on each section. For distinct i,j we have

    |fᵢ(n)| + |fⱼ(n)| ≤ 16.

Indeed the full transform at that frequency and any label frequency has magnitude at most 96−80=16. Averaging it times the character of i over the label frequencies on either prescribed sign of the character of i+j isolates fᵢ(n)±fⱼ(n).

By [Kasami–Tokura](cubicfactor.md) a section of weight twelve is the symmetric difference of two three-flats meeting in a line. Its support spans a five-flat. Its transform has magnitude twelve on the three-dimensional space Vᵢ of constant normals, and four on every other normal annihilating that line direction. This follows directly by adding the two flat transforms and subtracting twice the line transform. A section of weight fourteen has at least two independent constant normals, since the two three-flats meet in a point, or the word has two affine factors times a quadratic on six letters. One of its nonzero constant normals annihilates the line direction of the weight-twelve section. This contradicts the pair bound, so fourteen never occurs.

We thus have four sections of weight twelve and three of weight sixteen. No Fano line can consist of three twelves. The four light labels consequently have sum zero. Indeed any three are a basis, and the fourth must be their sum. Their spaces Vᵢ are pairwise disjoint except at zero by the pair bound. They are precisely the spaces of linear factors of Dᵢ, since the fifth part is a product of the three constant normals and a rank-four pair on the remaining coordinates. A rank-four pair has no linear factor. In particular K cannot have a linear factor.

## Four products with disjoint factor spaces

We finish by exterior algebra. Juxtaposition denotes exterior product. On the empty section K uses at most six coordinates by the [empty section theorem](upper712.md#empty-sections). Extend to six coordinates, whose covector space we call E. We claim that in a suitable basis of E,

    K = abx + acy + bcz.

Indeed a contraction of rank four must exist, since otherwise all contractions have rank at most two and K is simple by the [contraction argument](../spectral/odd.md). A contraction on six variables has rank at most four. Write K=tR+uS+H with R a nonsingular pair on four letters, S a pair there and H a triple there. Absorb H by changing t since multiplication by R maps the four letters isomorphically onto the triples. Now RS=0 by the divided square. Replacing S by S+R if needed makes its divided square zero, since R has nonzero divided square. It cannot be zero since K has no factor. Take its two factors as a,c. Since RS=0, R has no term disjoint from a,c and by nonsingularity can be written ab+cd for suitable b,d. This gives the claimed form after renaming.

Put U=span(a,b,c). For a nonzero L in E the linear factors of KL are as follows.

* If L belongs to U, KL is a four-volume whose four-dimensional factor space contains U. For different such L these spaces intersect exactly in U.
* Otherwise KL has a two-dimensional factor space meeting U in a line.

For the first statement use the isomorphism from U to span(x,y,z) given by KL=abc times the corresponding letter. For the second, change basis in U and correspondingly in x,y,z so that L=x+αa+βb+γc. Modulo L the form K becomes c(γab+ay+bz), with the pair of rank four. Thus the two factors span L,c.

Complete E by letters g,h. On each light label write

    Pᵢ = εgh + gL + hM + R,     L,M in E,    R in Λ²E.

We have ε=0. Otherwise no nonzero element of E divides Dᵢ by its gh coefficient and the absence of factors of K. Yet dim Vᵢ=3 forces a nonzero intersection with E. Also L,M cannot both vanish since then Dᵢ would be a nonzero five-form on six letters and hence simple.

If L,M are independent, every factor of Dᵢ belongs to E by comparing the gh coefficient after multiplying by the factor, using injectivity of multiplication by K on letters. Thus Vᵢ consists of common factors of KL and KM. The list above forces L,M in U and Vᵢ=U.

Otherwise write Dᵢ=tᵢ KLᵢ + KR with tᵢ a nonzero letter in span(g,h) and Lᵢ nonzero in E. All factors belong to E+span(tᵢ), so at least two independent factors belong to E and divide KLᵢ. If Lᵢ is outside U these include the entire two-dimensional factor space of KLᵢ. If Lᵢ belongs to U all three factors lie in E. Indeed a factor tᵢ+v with v in E would give Dᵢ=(tᵢ+v)KLᵢ by comparing coefficients, making Dᵢ simple. Therefore in this case Vᵢ is a three-space in the four-space of factors of KLᵢ.

Every Vᵢ thus meets U nontrivially, so none can equal U. Only the last, dependent case occurs. The four Lᵢ are distinct, since a repeated one would give intersecting factor spaces in either case. Now the four Pᵢ sum to zero by linearity in the labels. Comparing the mixed terms gives

    Σ tᵢ ⊗ Lᵢ = 0.

All tᵢ must coincide. If exactly two different letters occur, the sums in each group must vanish, impossible with four distinct nonzero Lᵢ. If all three nonzero letters occur the group sums must coincide, impossible since two groups are singletons.

Choose a nonzero direction p annihilating E and this common letter. Then p annihilates K by contraction, and all four Pᵢ have zero contraction along p as well. The labels span the label space. Hence the full contraction of A along p uses only the three label coordinates and has rank at most two. This contradicts the contraction bound.

Thus c=96 is impossible. Combining the results gives **D≤404** throughout the even case with Ξ=0. At D=404 one must have c=100. In particular **w=912 is excluded in this case**.
