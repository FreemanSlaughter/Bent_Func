# Disjoint triples at weight 688

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Classification.** Exactly 18 affine classes of eleven-bit cubic words of weight 688 have a minimum ten-bit section of weight 224 of disjoint-triples type. Six classes have essential dimension nine, nine have dimension ten and three have dimension eleven. None contains a zero nine-flat. These counts classify the residue T before imposing the odd-phase constraints. The [phase calculation](phase_tri688.md) takes up all 18 classes.

Use triples x and y, a bit u and four bits z in that order. With δ the zero indicator of a triple, the [representatives](check_triples688.py) are

    A = δ(x)+δ(y),
    T = A+u[Q(x,y)+Σ zᵢ dᵢ(x,y)+Σ z_(ℓ+2j−1) z_(ℓ+2j)].

Here the first sum uses ℓ linear forms dᵢ and the second uses k pairs. Bits 0–2 encode x, bits 3–5 encode y. The entries for Q are monomial masks, with 0 denoting the constant one. The [transcript](triples688_checks.txt) gives the list in model order starting at 0.

## Exhaustion

The parallel section at u=1 differs from A by a word of degree at most two. Apply the [normalization at weight 640](triples640.md). Split off the nonsingular z pairs, remove their mixed terms by affine translations and choose a basis of the remaining z variables to have independent coupling slopes. The sign sum on this parallel section is 1024−2(688−224)=96, so every affine dependency among the couplings has zero constant. Translate x,y at u=1 by a shear to make all the couplings linear. Each pair contributes a factor two and each other z bit contributes two on the common kernel, giving

    Σ_(d₁=⋯=dℓ=0) (−1)^(A+Q) = 6 · 2^k.

The [sign-sum tables](nine648.md) allow (k,ℓ)=(0,3), (1,0), (1,1) or (1,2).

For ℓ positive use [the same twelve lists as at 672](triples672.md). The intersection dimensions of the span of the dᵢ with the two coordinate triples, up to interchange, determine its orbit. Take bases of the intersections and match the remaining independent projections in pairs. The checker tries every quadratic or lower Q on the common kernel, with its constant determined by the sign. Two extensions with identical restriction differ by a sum of products of the dᵢ with affine forms, removable by translating the corresponding zᵢ. The [orbit moves](check_triples640.py) on the kernel are changes of triples preserving the kernel or translations on the parallel section by vectors in the kernel. A basis change among the slopes is absorbed by the inverse change on the zᵢ. These moves give 12 representatives from 4,048 completions.

When ℓ=0, translating x and y on the parallel section removes all six internal quadratic coefficients. Indeed the three coefficients on a triple from translating its cubic monomial are the three translation coordinates in reverse complementary order. Each triple basis change fixes A. Thus the cross matrix may be taken diagonal with r ones, 0≤r≤3. The checker evaluates all affine completions for each r and groups the admissible words by independent changes of the triples and exchange preserving the diagonal cross term.

| Cross rank | Completions | Representatives | Models |
|---:|---:|---:|:---|
|0|14|1|12|
|1|12|1|13|
|2|15|3|14–16|
|3|21|1|17|

For each resulting word the largest nonconstant Walsh magnitude is 2·688−4·224=480, so the designated section is minimum. The rank of the frequency support gives the essential dimension. Absolute Walsh histograms distinguish all 18 representatives. A zero nine-flat would require three nonconstant coefficients with magnitudes summing to at least 2048−672=1376 by Fourier inversion on its two labels. Even the three largest magnitudes fail this bound in every case.

Run `python3 check_triples688.py` with NumPy 2 and assertions enabled.
