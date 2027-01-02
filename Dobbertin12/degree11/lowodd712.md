# The low hyperplane sections at sixteen weights

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Let T have degree at most three on eleven bits, nonconstant on every hyperplane. Write w for its weight and m for its minimum hyperplane weight. Assume w = 712, 728, …, 952. The following is a joint classification **up to affine input equivalence**, before the degree-nine phase conditions.

* For m < 288 there are exactly 2,388 classes. The 35 at m = 224 were [excluded for the degree-nine problem](nine680.md). The remaining 2,353 at m = 256 or 272 have just 49 distinct cubic parts up to linear equivalence. All 49 already occur by w = 744.
* Even without the upper bound on m, **135 cubic parts suffice** whenever m ≥ 256 and some nine-flat has weight 64. The numbers first attained at 712, 728, 744, 760 and 776 are 6, 21, 40, 50 and 18. No new cubic part occurs later in this progression.
* In particular at 920, 936 and 952 one must have m ≥ 288.

| w | m = 224 | m = 256 | m = 272 |
|---:|---:|---:|---:|
|712|6|3|3|
|728|9|13|21|
|744|9|40|100|
|760|6|75|321|
|776|3|75|587|
|792|1|40|587|
|808|1|13|324|
|824|0|3|106|
|840|0|1|28|
|856|0|0|9|
|872|0|0|2|
|888|0|0|1|
|904|0|0|1|
|920–952|0|0|0|

## Reduction to one section of weight 64

Use the [section lemmas](nine648.md). Each such T has essential dimension eleven since lifting a cubic from ten bits gives weight divisible by sixteen. No nine-flat can carry the zero word. Otherwise the other three parallel sections are quadratic or lower with weights divisible by sixteen.

For m < 256 the small-weight theorem now forces the disjoint-triples type with m = 224. The second ten-flat has sign sum h = 1024 − 2(w − 224), which is 16 modulo 32. Apply the section sum formula on the four extra bits. With no split pair, the six-bit core is restricted to at least two bits and has an even sum. With one pair the restricted sum is divisible by four on at least four bits. Each would make h divisible by 32. Thus there are two pairs, with unrestricted core sum h/4 and |h| ≤ 144. The [same reduction as at 712](low712.md) gives the representatives by trying four diagonal cross ranks and all affine corrections on the six bits.

Now 256 ≤ m < 288. Write r for the lightest nine-flat in a lightest ten-flat. With the nonconstant peak 2m − 4r of the ten-flat, the [variance and third cuts](nine648.md) exclude r ≥ 128 for each m in {256,264,272,280}. For r < 128 the factor case gives m ≥ 3r, hence r = 64. In the disjoint-triples case r = 112 the peak is at least 96, forcing m ≥ 272. At m = 272,280 the parallel nine-flat has sign sum 192,176 respectively. One split pair would require a core sum greater than 36. With no split pair a nonconstant coupling would repeat this magnitude at a nonzero frequency, exceeding the peak 2m − 448. With no coupling the core sum would be 24 or 22, impossible since it is 4 modulo 8. This proves the reduction.

## Simultaneous pencil and mixed-term reduction

Take **any** m ≥ 256 and a nine-flat of weight 64. Choose label bits s,t so its label is 00. Its word is δ(x), the zero indicator on a triple x. Denote the other six coordinates by y. Each nonzero label carries δ(x) plus a quadratic-or-lower correction, with weight at least 192 because its union with the zero label is a hyperplane. The three correction polars sum to zero by degree.

For pure y rank 2k the corrected sign sum is zero or 2^(6−k) times the sum of δ plus a quadratic on an affine x-flat of codimension at most 6−2k. For k ≤ 2 this is divisible by 32, since at k = 2 the flat has at least one free bit. For k = 3 the sum is ±16 or ±48. Since δ has sign sum 384 and 2048 − 2w is 16 modulo 32, an odd number of the pure y polars are nonsingular. This also excludes m = 264 and 280 in the preceding reduction, where the other nine-flat in the lightest ten-flat would have sign sum 112 or 80.

Order the three pure y polars at labels 10,01,11 as P,R,P+R with R nonsingular and rank P ≤ rank(P+R). Rank subadditivity gives just three triples of ranks for (P,P+R,R), namely (2,4,6), (4,4,6), (6,6,6). Fix R = ab+cd+ef in y coordinates. Enumerate all 2^15 choices for P, storing the alternating entries in lexicographic pair order from the low bit. The numbers satisfying the three rank tests are 336, 10,080 and 5,760.

On y covectors use the 63 transvections u ↦ u + ⟨u,v⟩v for v nonzero and the fixed pair-swap symplectic form. The checker verifies each map preserves R. Orbit traversal, also allowing exchange of P and P+R when both have rank six, leaves masks 1, 36, 41, 692. If paths g_A and g_B take a representative to A and B and an edge g takes A to B, the composition g_B⁻¹ g g_A fixes the representative. Only verified maps fixing both polars are used below. Early stopping in the collection of these maps cannot remove any inequivalent case.

Translate y linearly in x to eliminate all mixed terms at label 01 using R. The mixed terms on 10 and 11 are then identical, say xᵀMy. A change of x basis preserves δ and reduces M to a basis of its row space followed by zero rows. For dimensions zero through three enumerate these subspaces of the y covectors under the verified stabilizers. This leaves 158 choices of (P,M). Translate x linearly in s,t to clear the pure x pairs at 10 and 01, using the three contractions of the cubic triple. The pairs at 11 then vanish as well. We obtain

    T = δ(x) + s(P(y)+xᵀMy) + tR(y)
        + sA₁ + tA₂ + st(A₁+A₂+A₃),

where each Aᵢ is an arbitrary affine form in x,y. Terms of degree below two in representatives of P,R are absorbed into the Aᵢ.

## Completions and equivalences

For each nonzero label enumerate all affine corrections of sign sum at most 128, including both choices of constant when the sum vanishes. Translations of y can be chosen independently on the three labels because they are affinely independent in the label plane and the zero label ignores y. The [generator](lowodd712.cpp) takes one correction per such orbit. At every nonzero nine-bit frequency with section coefficients a,b,c,d the peak over label frequencies is

    max(|a+b|+|c+d|, |a−b|+|c−d|).

At frequency zero take only the three nonconstant label coefficients. The overall peak is 2w − 4m. Of 1,684,224 completions, 1,684,184 meet the weight and m ≥ 256 tests. Exactly 25,487 have m < 288. The [signed Walsh comparison](equiv672.cpp), with a variable constant-coefficient check, identifies 2,353 classes among these. Any matching map must preserve the signed transform up to a character on the entire frequency space. The support spans because T has no period. The initial color tests only accelerate the map search.

To classify the cubic parts alone, remove the st times y term by translating y by s times a vector z whose contraction with R equals that y covector. This alters the other terms only in degree ≤ 2. Thus only the eight possible st times x slopes need be tried per (P,M). Compare all 1,264 parts with each other and the eight non-triples representatives from [weight 712](low712_models.txt). The [cubic comparison](cubictop704.py) verifies the returned substitutions. Keeping only the parts attained in the completion histogram gives the two lists above. For m < 288 the first occurrences are 6, 21 and 22 at weights 712,728,744.

## Reproduction

Run `bash verify_lowodd712.sh` with GNU C++17, Python 3.11 or later and NumPy 2. The [checker](check_lowodd712.py) and generator reproduce the [counts](lowodd712_checks.txt), [triples](lowodd712_triples.txt), [other representatives](lowodd712_models.txt) and their [index](lowodd712_index.txt). Index columns give zero-based row, w, m and the zero-based row of the [49 cubic parts](lowodd712_tops.txt). The [135-part list](lowodd712_alltops.txt) uses its own numbering. Word lines start with dimension, followed by ANF monomial masks. In the cubic-part lists ignore masks of degree below three.
