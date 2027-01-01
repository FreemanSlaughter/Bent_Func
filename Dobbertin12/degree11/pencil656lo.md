# Zero nine-flats at weight 656 and the four minimum-192 classes

Let T be an eleven-bit cubic of weight 656 that is nonconstant on every affine hyperplane, as in the [degree-nine reduction](progress640.md). Write m for its least hyperplane section weight. This note derives the possible weight triples on the translates of a zero nine-flat and classifies the case m=192. **A zero nine-flat exists exactly when m is 128 or 192. For m=192 there are exactly four affine classes.** The case m=128 is classified in [the minimum-128 note](small656lo.md). The method is that of [the weight-640 classification](pencil640.md).

## Weight triples

Suppose T vanishes on the nine-flat z=u=0. Every monomial of T contains z or u, so

    T=z g₁+u g₂+zu(g₁+g₂+g₃),                                      (1)

where g₁,g₂,g₃ are the restrictions of T to the labels (z,u)=(1,0),(0,1),(1,1), regarded as words in the other nine coordinates x. By degree g₁,g₂ are quadratic or lower and g₁+g₂+g₃ is affine. Hence the polars satisfy Z₃=Z₁+Z₂. Conversely any three words with these properties define a cubic by (1). Each gᵢ is nonzero and the union of the zero flat with label i is a hyperplane. So the weights wᵢ of the gᵢ satisfy

    w₁+w₂+w₃=656,    wᵢ≥m.

A nonzero word of degree at most two on nine bits with polar half-rank h has weight 256−2^(8−h) or 256+2^(8−h) for 1≤h≤4, or 256, or 512 for the constant. Call the first two kinds light and heavy. The half-ranks of the three polars satisfy the triangle inequalities. A direct search, repeated by the [checker](check_pencil656lo.py), gives exactly four unordered triples.

| Weights | Half-ranks |
|:---|:---|
|128, 240, 288|1, 4, 3|
|128, 256, 272|1, 3 or 4, 4|
|192, 192, 272|2, 2, 4|
|192, 224, 240|2, 3, 4|

Indeed with least weight 128 the other two sum to 528, and the only pairs of quadratic weights are 240+288 and 256+272. With least weight 192 they sum to 464, giving 192+272 and 224+240. Three weights of at least 224 sum to at least 672.

Thus a zero nine-flat forces m≤192. Conversely by [Kasami–Tokura](cubicfactor.md) a ten-bit word of degree at most three and weight below 224 has weight 128 or 192 and is a product x₁x₂x₃ or x₁(x₂x₃+x₄x₅) of independent affine coordinates, so it vanishes on a nine-flat. A word of degree at most two on ten bits weighs at least 256. So m≤192 gives a zero nine-flat inside a lightest hyperplane. On that flat the light translate has weight m.

## Normal form for m=192

Let u=0 be a hyperplane of weight 192 and T=z(ab+cd) on it. Then (1) holds with g₁=ab+cd, and the other two labels have weights (192,272) or (224,240) in some order. The substitution z↦z+u exchanges labels 2 and 3 and fixes label 1. So take w₂≤w₃. All three words are light or heavy. None is balanced.

**Independent translations.** For vectors t₀,t₁,t₂ of the nine-bit space the affine map

    x ↦ x+t₀+t₁z+t₂u

fixes z,u and translates the labels 1,2,3 by t₀+t₁, t₀+t₂, t₀+t₁+t₂ respectively. These three vectors are arbitrary. A linear change A of x replaces every gᵢ by gᵢ∘A. A light or heavy word is determined by its polar and its weight up to translation. Therefore **the class of T is determined by the weights and the class of the pair (Z₁,Z₂) under linear changes of x.**

Write P=Z₁, Q=Z₂, of ranks 4 and r, and let I_P, I_Q be their images in the covector space. Each polar is a nondegenerate element of the exterior square of its image. Equivalently it defines a symplectic inverse form on the image, and a basis a,b,c,d of I_P gives P=ab+cd exactly when it is a symplectic basis. Put S=I_P∩I_Q and s=dim S. The image of P+Q lies in I_P+I_Q, of dimension 4+r−s≤9.

* **Weights (192,192,272).** Here r=4 and P+Q has rank eight, so s=0. Choose symplectic bases a,b,c,d and e,f,g,h of the two images. This gives P=ab+cd, Q=ef+gh and the single class V1.
* **Weights (192,224,240).** Here r=6 and P+Q has rank eight, so s is 1 or 2.
  * s=1. By Witt extension the generator a of S extends to symplectic bases a,b,c,d of I_P and a,e,f,g,h,i of I_Q. The nine covectors are independent. This is V2, and P+Q=a(b+e)+cd+fg+hi has rank eight.
  * s=2. Each inverse form restricts to S as a nonsingular or a zero form. If both are nonsingular, then P=ab+cd and Q=ab+ef+gh with S spanned by a,b, since the exterior square of a plane is one-dimensional. Then P+Q has rank six. If both vanish, P=ab+cd and Q=ae+cf+gh with S spanned by a,c, and P+Q=a(b+e)+c(d+f)+gh again has rank six. If only the inverse of P is nonsingular on S we get P=ab+cd, Q=ae+bf+gh, which is V3. If only the inverse of Q is nonsingular we get P=ab+cd, Q=ac+ef+gh, which is V4. In both cases P+Q has rank eight. In each case the two bases exist by Witt extension and their union is a basis of I_P+I_Q.

On label 3 the word of weight 240 with polar P+Q is a translate of the homogeneous form. On V1 it is a translate of ab+cd+ef+gh+1. Using coordinates z,u,a,…,i from the low bit and labels z+2u we obtain the following list.

| Class | T | Core bits | Label weights | s | Ranks of the inverses on S |
|:---|:---|---:|:---|---:|:---|
|V1|z(ab+cd)+u(ef+gh)+zu|10|192, 192, 272|0| |
|V2|z(ab+cd)+u(ae+fg+hi)|11|192, 224, 240|1|0, 0|
|V3|z(ab+cd)+u(ae+bf+gh)|10|192, 224, 240|2|2, 0|
|V4|z(ab+cd)+u(ac+ef+gh)|10|192, 224, 240|2|0, 2|

## Separation

Each representative has exactly one zero nine-flat, by the checker. An affine equivalence therefore preserves that flat and permutes its translates preserving weights. For V2, V3, and V4 the three weights are distinct, so the ordered pair (P,Q) is intrinsic up to a linear change of x. Hence s and the ranks of the two inverse forms on S are invariants. They separate V2, V3, and V4. The label weights separate V1 from the others.

## Checks

The [checker](check_pencil656lo.py) performs the following.

* It enumerates the weight triples from the weight formula and the triangle inequalities.
* For each representative it recomputes the weight, all hyperplane section weights from the Walsh transform, and the largest nonconstant absolute Walsh coefficient 2·656−4·192=544. The section weights range from 192 to 464, so T is nonconstant on every hyperplane.
* It finds all zero nine-flats by requiring the four signed Walsh coefficients on a dual plane to sum to 2048. Each class has exactly one.
* The absolute Walsh and autocorrelation histograms of V1, V2, and V3 are distinct. Those of V3 and V4 coincide. The checker evaluates the two inverse forms on S for both and finds the ranks in the table.
* As a test of the case analysis it fixes P=ab+cd and runs over all nonsingular alternating forms Q on the adapted axes. These are the 28 forms on e,f,g,h, the 13888 forms on a,e,f,g,h,i, and the 13888 forms on each of a,b,e,f,g,h and a,c,e,f,g,h. The rank of P+Q is eight exactly in the cases stated. In those cases the word (1) with the prescribed label weights has the invariants of its class. The counts are 28, 13888, 6720, and 7168.
* As an independent test it draws random cubics (1) with g₁=ab+cd, a random quadratic g₂ of polar rank at most eight built from two to four products of random linear forms, and a random affine coefficient of zu. It keeps those of weight 656. Each has minimum 192. It computes the class from the polars by the invariants of the proof and confirms the Walsh and autocorrelation histograms of that class. All four classes occur at least 25 times.

Run with Python 3.10 or later and NumPy 2, assertions enabled, in the degree11 folder. The run takes about forty seconds.

    python3 check_pencil656lo.py

The phase conditions exclude all four classes. See [the minimum-192 exclusion](medium656lo.md).
