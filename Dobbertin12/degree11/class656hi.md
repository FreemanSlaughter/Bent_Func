# Weight 656 in degree nine: the classes with minimum section at least 224

In the [degree-nine cubic problem](progress640.md) let T be the eleven-bit residue word, of weight w=656, with both levels meeting every affine hyperplane. Let m be the smallest weight of T on an affine hyperplane. We use the tools and notation of the [note at 648](nine648.md): U is a ten-bit section of weight m, r is the smallest weight of U on a nine-flat, and δ is the indicator of zero on a triple.

**Result.** Either m is 128 or 192 and a lightest section has an affine factor, or T is affinely equivalent to exactly one of the five words below. The first has m=256 and the others have m=224. The free coordinates are omitted.

| Label | Representative | Core bits | Automorphisms |
|---|---|---:|---:|
|b0|δ(x)+s[ab+(1+x₁)c]+t[cd+(1+x₂)a]+st(a+c)|9|768|
|t0|δ(x)+δ(y)+u[x₁+x₁y₁+z₁z₂]|9|27648|
|t1|δ(x)+δ(y)+u[x₂+y₁+x₁y₁+x₂y₂+z₁z₂]|9|1536|
|t2|δ(x)+δ(y)+u[1+x·y+z₁z₂]|9|8064|
|t3|δ(x)+δ(y)+u[z₃(x₁+y₁)+z₁z₂]|10|442368|

The cases m=128 and m=192 are not treated here. The [checker](check_class656hi.py) verifies every computational statement below. The phase calculation for the five words is in the [next note](high656hi.md).

## The cuts

**No affine factor at 224 or 240.** By [Kasami–Tokura](nine648.md) a section of weight below 256 is of factor type with weight 128, 192, 224, or 240, or of triples type with weight 224. A lightest section of factor type vanishes on a nine-flat, and each of the other three translates of that flat carries at least m points. Hence 3m≤656, which fails for 224 and 240. So m≥224 leaves the triples type at m=224 and the range m≥256.

**The first and second cuts.** Let m≥256. The variance comparison with N=2048, s=656, and p=1312−4m fails from m=320 on. For each remaining m the peak bound 2m−4r≤1312−4m and the variance comparison on U leave the following ranges. Put P=min(1312−4m, 2m−4r).

| m | Range of r | Outcome |
|---:|---:|---|
|256|56–120|r=64, then weights 192, 192, 208|
|264|68–116|none|
|272|80–116|triples, six-bit sum 24|
|280|92–120|triples, six-bit sum 22|
|288|104–124|triples, other section 8·46|
|296|116–128|r=128, third cut with P=80|
|304|128–132|third cut with P=96 and P=80|
|312|none| |

The arguments are those at 648. For r<128 the lightest nine-bit section V of U is of factor type with r in {64,96,112,120}, and then m≥3r, or of triples type with r=112, and then 96≤P. This leaves r=64 at m=256 and r=112 at m=272, 280, 288.

At m=256 and r=64 the other three translates of the nine-flat weigh at least 192, are multiples of 8, and sum to 592. They are 192, 192, 208 or 192, 200, 200. Weight 200 is [not attained](nine648.md) by δ(x) plus a quadratic.

At m=272, 280, 288 the parallel nine-bit section of U has sign sum 192, 176, 160, which is 2^(3−k)s. A pair would need s equal to 48, 44, 40, above 36. A nonconstant coupling repeats the magnitude at a nonzero frequency, above P, which is 96, 112, 128. So s is 24, 22, or 20 on six bits, and only 20 is 4 modulo 8. At m=288 the word U ignores the three extra bits. The parallel ten-bit section has weight 368 and sign sum 288, above the bound 160 on nonconstant coefficients. As at 648 it ignores the three bits too, and is eight copies of a seven-bit word of degree at most three and weight 46, which is not a multiple of four.

**The third cut.** Let V have degree at most three and weight r on nine bits, with nonconstant coefficients of magnitude at most P. Then (r,P) is none of (128,96), (128,80), (132,80). Indeed let r₂ be the smallest weight of V on an eight-flat. It is a multiple of four, and 2r−4r₂≤P gives r₂≥40, 44, 46 respectively. If r₂≥64 then r₂=64, since r₂≤r/2. For r=128 all nonconstant coefficients vanish, which is impossible. For r=132 the peak is 8, and Parseval would need 511·8²≥512²−248². If r₂<64 the lightest eight-bit section is of factor type with r₂ in {32,48,56}, and the zero flat gives 3r₂≤r, so r₂=32, below the bound. Or it is of triples type with r₂=56 and has a coefficient of magnitude 48, above 2r−4r₂.

At m=296 the range leaves r=128 with P=80, since 116 and 124 are not weights and 120 is of factor type. At m=304 it leaves r=128 with P=96 and r=132 with P=80. This finishes the cuts. The checker reproduces the table and the list of remaining types by the [procedure of the earlier note](check_nine648.py).

## Disjoint triples

Let m=224 and U=δ(x)+δ(y) at u=0, with four further bits. Then T=U+uR with R quadratic or lower. The parallel section has weight 432 and sign sum 160=2^(4−k)s. By the [sum formula](nine648.md) and the table of six-bit sums, k=1 and s=20 on a flat Φ of codimension ℓ in {0,1}. Indeed for k=0 the value 10 is not a sum on any flat, for k=2 the value 40 exceeds 36, and a flat of dimension four has sums at most 16. Changes of basis and translations of the four bits act on the whole space and do not change U. After them R consists of one pair z₁z₂, a word Q on (x,y), and the two remaining bits times affine words on (x,y). The common zero set Φ of these two affine words is nonempty of codimension at most one, so one of them vanishes after a change of basis. Thus

    R = z₁z₂ + Q(x,y) + z₃A(x,y),

with Q quadratic or lower and A affine. The fourth bit is unused.

**ℓ=0.** Here A=0, and B=U+Q has sign sum 20 on six bits. Translating (x,y) on u=1 translates B. Linear maps of x and of y and their exchange preserve U. The nine-bit Walsh coefficients of T are 4Â(a)±2B̂(a) at frequencies without z and ±2B̂(a) at the others, where Â is the six-bit transform of U. The peak bound 2w−4m=416 on eleven bits therefore reads

    |B̂(a)|≤52 for all a,    2|Â(a)|+|B̂(a)|≤52 for a≠0.

The checker runs through all 2²² words Q, finds 73472 words B, and computes their orbits under the maps above. There are three orbits, of sizes 6272, 56448, and 10752, containing t0, t1, and t2. A second enumeration clears the internal pairs of Q by translation and diagonalizes its cross matrix, [as at 640](triples640.md). It finds six candidates, in the same three classes.

**ℓ=1.** Here A is nonconstant. A translation of (x,y) on u=1 removes its constant, and the maps preserving U bring its linear part to x₁ or to x₁+y₁. Shearing z₃ by an affine function changes Q by a multiple of A, so only the restriction of Q to Φ={A=0} matters, and the sign sum of U+Q on Φ is 20. The checker enumerates all 2¹⁶ quadratics on Φ for both forms. None occurs for x₁. For x₁+y₁ there are 32, all within the peak bound and all equivalent to t3.

## The boundary type

Let m=256 and r=64. Use two label bits s,t for the four translates of the nine-flat, a triple x, and six further coordinates y. The first word is δ(x), and

    T = δ(x) + sA₁ + tA₂ + st(A₁+A₂+A₃),

with A₁, A₂, A₃ quadratic or lower and A₁+A₂+A₃ affine. A change of labels puts the weight 208 at s=t=1. In the [sum formula](nine648.md) for δ(x) plus a quadratic on nine bits, the sign sum 128 of weight 192 allows (k,ℓ,s) in {(0,0,2),(0,1,2),(0,2,2),(1,1,4)}, and the sum 96 of weight 208 allows only (2,0,6). Here 2k is the rank of the polar on y.

The three polars on y sum to zero. The third has rank four and the first two have rank at most two. So the first two have rank two and independent factor planes, and in a suitable basis y=(a,b,c,d,e,f) they are ab and cd. Shift a,b by linear forms in x to clear the a and b columns of the mixed part of A₁, and shift c,d to clear the c and d columns of A₂. These shifts change only internal x pairs elsewhere. Translate x by linear functions of the labels to clear the internal x pairs of A₁ and A₂, [as at 640](boundary640.md). This is possible because the contractions of δ give all three pairs. Then

    A₁ = ab + Σ (μⱼ·x)yⱼ over j in {c,d,e,f} + affine,
    A₂ = cd + Σ (νⱼ·x)yⱼ over j in {a,b,e,f} + affine,

and A₃ is their sum up to an affine word. The checker tests all 8⁴ column choices for each of the first two words by looking for the required magnitude in the Walsh transform. Exactly the 105 choices spanning one dimension occur, in accordance with (k,ℓ)=(1,1). The third word occurs exactly when the e and f columns of the two mixed parts agree. Up to linear changes of x the two spanning vectors are (x₁,x₁) or (x₁,x₂).

For each remaining choice the checker takes every affine completion of the three words with the required signed sum. This gives 67584 words T of weight 656. Of these 9216 distinct words satisfy the peak bound 2w−4m=288, and all of them ignore e and f. They form one affine class, with representative b0. For b0 the weights on the four nine-flats are 64, 192, 192, 208.

## Equivalence and direct checks

Equivalence is decided by the [Walsh search](boundary640.md) of the 640 classification, which verifies the signed equality of transforms for every map it returns. The five representatives are pairwise inequivalent since their automorphism groups have different orders.

For each representative the checker recomputes from the Walsh transform the weight 656, the minimum section m, the minimum r on a nine-flat of a lightest section, and the degree. The values of (m,r) are (256,64) for b0 and (224,64) for the others.

## Verification

Run with NumPy 2 or later and assertions enabled. The classification takes about 70 seconds.

    python3 check_class656hi.py

The script **bash verify_656hi.sh** runs it together with the [phase calculation](high656hi.md). The [recorded output](656hi_checks.txt) lists the cuts, the counts above, and the five models.
