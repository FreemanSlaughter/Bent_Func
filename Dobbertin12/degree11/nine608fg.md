# The two minimum-192 models at 608

For F and G on the [class list](nine608.md) write T=zP+uQ with P=ab+cd and Q=be+af or ef+ag. Use independent coordinates z,u,a,b,c,… in this order from the low bit. Distinguish letters used for weights from coordinates. Put i=z+2u indexing the four nine-bit sections. Their residue polars Zᵢ are 0,P,Q,P+Q. The nonzero labels have weights 192,192,224.

## Phase and section comparisons

Use the [576 phase cover](phase576.md), including the derivative symmetries and the quotient by shears and translations. The generator's initial test at defects (254,36) is a relaxation. Apply the [608 defect and unused-coordinate bounds](phase608.md) to obtain upper bounds b* on b and e* on e=3c+4z₁. Here b counts the ones of B on T=0 and c counts all ones of C. Write A for the B weight at label zero and β=b−A. Let Pᵢ be the four phase polars, Gᵢ=Γ(Pᵢ) their divided squares, and dᵢ the four C weights. By the [four-section argument](planes448.md) all eight restrictions are quartic or lower. Their fourth parts on B and C are respectively

    K+Γ(Zᵢ),    K+Gᵢ.

Apply the [joint section costs](phase576.md) to get a lower bound on A from e*. The [checker](check_nine608fg.py) next imposes the following 120 eight-flat comparisons.

On each of labels j=1,2 the quadratic is a sum of two pairs. On these four coordinates consider the fifteen affine planes on which it vanishes. Extend each by all five other coordinates to a seven-flat H. Join H to each of its four parallel translates on label zero to obtain four inactive eight-flats. Apply the [eight-section comparison](nine576j.md) to each with c bounded by the greatest even integer at most e*/3. Each resulting B floor is at most b*. Label zero has incidence 15 and the inactive points of label j have incidence 24, checked by enumeration. Thus the sixty floors for either j sum to at most 24b*−9A and all 120 sum to at most 30b*.

Try A=0,32,48,56,60 and even A from 64 to b*, subject to its first lower bound. For a fixed H let S be the sum of its four floors. The B weight on H is at least

    M(H) = max(0, ceil((S−A)/4)),

since the four translates on label zero partition that label. On each j take the larger of the maximum M and the ceiling of their sum divided by six, the incidence on this label before repetition. Add the two results for a lower bound on β. Require A+β≤b*. For each surviving A retain the largest remaining floor(e*/3) as a cap on c.

| Model | Cover | Generator test | Nine-bit test | Incidence | One slope | Two independent slopes |
|---|---:|---:|---:|---:|---:|---:|
| F |54224|40933|1018|456|168|288|
| G |50567|42282|1286|328|106|222|

All survivors have exactly 1024 Walsh magnitudes 64 and the rest zero, so **b+c≤284**. Each Pᵢ has rank at least six. Each pair difference Gᵢ+Gⱼ has exterior multiplication rank at least seven on linear forms. There is a free direction h along which Δₕq is a nonzero linear function of the two labels alone. These are the slopes counted above, found in the span of the free coupling masks. Every such h annihilates each Zᵢ and Pᵢ, so all eight fourth parts have the same contraction by h.

## No coupled direction can have zero contraction

Assume the contraction is zero. Let j be the nonzero label where the slope vanishes, and I the two other nonzero labels. The h derivatives of the sections are quadratic or lower on the eight-bit quotient. Write Eᵢ,Fᵢ for their B,C polars. By the [coupled-direction identities](nine544five.md),

    Eᵢ+Fᵢ=L+[i in I]Pᵢ,      Σ Fᵢ=Zⱼ.

Use half-ranks s for E₀ and rᵢ for Fᵢ. A derivative of half-rank t requires parent weight at least R(t) with R=(0,64,96,112,120). We have Σrᵢ≥rank(Zⱼ)/2.

If A=0 then every C weight is at least 64. In rank six a section varying along h costs at least 88 by [rigidity](last448.md), and in rank eight every section costs at least 92 by the individual comparison. Two nonzero Fᵢ therefore give c≥304. Just one gives c≥96+3·64=288. Both are impossible.

For A>0 use the [derivative comparison at 576](nine576gh.md) with the following explicit parameters. Define p(i,k) as the smaller of rᵢ+rₖ and the sum on the complementary pair. A lower bound t on both half-ranks of Eᵢ and Eᵢ+Zᵢ costs at least Uᵢ(t) inactive B ones there, where

    Uᵢ(t)=0 for t≤0,   Uᵢ(t)=vᵢ−128/2^t for t>0,
    v₁=v₂=80, v₃=72, with U₃(1) increased to 24.

Indeed expand the indicator of derivative one and residue zero. The inactive quotient sizes are 160,160,144. The two quadratic sign sums each have magnitude at most 256/2^t. For i=3 and t=1 one half-rank must reach two since Z₃ has rank six.

For i in I use t=3−s−p(i,0). This follows from Eᵢ=E₀+Pᵢ+Fᵢ+F₀, since replacing the F pair by its complement adds Zⱼ and adding either or both Zⱼ,Zᵢ to Pᵢ still gives a phase polar. If Eⱼ is zero or Zⱼ we may instead compare with Eⱼ and take the better bound 3−min(s+p(i,0),p(i,j)). Otherwise label j costs at least Uⱼ(1). Take the smaller of the two resulting sums as a floor for β.

The checker scans all five half-ranks from zero to four. Charge A at least max(32,R(s)). With no C zero charge each section at least max(32,R(rᵢ)). There is at most one zero since the Gᵢ are distinct. Allow this only at rᵢ=0 and charge all others at least max(48,R(rᵢ)), since weight 32 gives a volume of multiplication rank five. The minima for A+β+c are 304 and 288 respectively for j=1,2, and 320 and 304 for j=3. All exceed 284.

## A common cubic costs sixteen

For every coupled direction h the common contraction is now a nonzero cubic. Thus A and all dᵢ are positive. On the eight-bit quotient the three derivatives of B at nonzero labels have this same cubic part, with potentially different lower terms. No two derivatives can both vanish on their respective inactive sets.

To check this, for each pair stack the monomial evaluation matrices on its two inactive sets. Use 56 shared columns of degree three, and separate blocks of 37 columns of degrees zero through two. The matrix has binary rank 128 and deleting the shared columns leaves rank 72, for every pair in both models. Hence the kernel requires zero cubic part. One may delete any one free bit in forming the quotient because T ignores the free space.

At least two products of the derivative with 1+Tᵢ are therefore nonzero. Each has degree at most five on eight bits and costs at least eight by the Reed–Muller minimum. Every derivative one counted costs at least one inactive parent one. Consequently **β≥16** and

    c ≤ 268−A.

## Final low-weight comparisons

The checker minimizes the sum of the four dᵢ, truncating each at 64. The possible positive truncated weights are 32,48,56,60,64. A value 64 represents any larger weight as well. For i≠j put D=Gᵢ+Gⱼ and let a₁,a₂ be its exterior multiplication ranks on linear and quadratic forms on nine bits. We give every additional test used.

**A against dᵢ.** If both are below 64, rank eight of Pᵢ is impossible by the individual comparison. In rank six neither weight can be 32 by the [translation and invariance argument](class0.md), since both words vary along h. Two weights 48 are impossible by the [factor-plane argument](phase608.md). At A=60 no dᵢ can be 48, by [the support argument at 576](nine576gh.md). That argument also gives the following for A=56 and dᵢ=48. The image of Pᵢ must be the intersection of the seven-dimensional support of K with the annihilator of h, for every coupled h. This is impossible with two independent slopes, since a nonzero combination would then annihilate K. With one slope two such labels have the same six-dimensional image, forcing a₁ odd by the alternating pairing on that image and the three extra coordinates. Thus their difference cannot have a₁=8.

**A C weight of 32.** The top is a volume. Two such weights are impossible because the common nonzero contraction gives three shared factors, whereas a₁≥7. If dᵢ=32 then dⱼ≥2(1+a₁+a₂) by [projection onto a detecting factor](nine544mixed.md). Indeed modulo the factor detecting h, D retains ranks a₁−1 and a₂−(a₁−1) on eight bits. The support pairing bound on each level gives at least 1+a₁+a₂ points. Cap this lower bound at 64 in the truncated comparison.

With two independent slopes choose the corresponding directions h₁,h₂. The volume must be abxy where a,b annihilate both directions and x,y are dual on them. Otherwise some nonzero combination has zero contraction. Now D is supported on the remaining seven covectors and the other top is abxy+D. This top has support dimension dim supp(D)+2, seen by contracting first along h₁,h₂ to recover all four volume coordinates. Since D is nonzero and not a volume its support dimension is at least six. By [Kasami–Tokura](cubicfactor.md) this rules out weight 48 and the seven-variable type of weight 56. In the other type of weight 56 the top has two factors. Each must belong to the seven remaining covectors, since the coefficients of x and y alone in its product with the top are scalar multiples of D. Hence both factors lie in the span of a,b by the xy coefficient. They divide D, forcing a₁≤7.

Weight 60 would give a sum of volumes on disjoint four-spaces. Each h contraction is a nonzero decomposable triple, so h acts on only one block. Otherwise the sum of disjoint triples has no factor. Both directions must act on the same block since the mixed contraction is ab. The other block is therefore supported on the seven remaining covectors. Write the first volume as ab(x+v)(y+w) by the mixed contraction, with v,w on the seven covectors. Absence of terms involving x or y alone forces v,w into the span of a,b. Then D is a volume, impossible.

**Two C weights of 48.** Each top has the form abR with R of rank four modulo its factor plane. The common contraction either detects the plane and has a unique linear factor in that plane, or is a triple containing the plane, as in [the 576 proof](nine576gh.md). In either case the two planes intersect, ruling out a₁=9. With two independent slopes we also rule out a₁=8. If any direction detects a plane it detects both. Taking the common contraction as bR, the two tops are abR and a′bR, since each is its contraction times a detecting factor. Their difference has at least two factors. Otherwise the two independent contractions are distinct triples whose common factor plane is both planes. Again the difference has two factors.

For each retained A the resulting minimum exceeds the smaller of its section cap and 268−A. This eliminates F and G. The [verification script](verify_progress608.sh) runs the generator, section costs, rank tests and final comparisons with assertions enabled.
