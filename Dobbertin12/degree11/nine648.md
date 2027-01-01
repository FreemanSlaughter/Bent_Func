# Weight 648 in degree nine

In the [degree-nine cubic problem](progress640.md) let T be the eleven-bit residue word and w=wt T. **The weight 648 is impossible.** More precisely, every word of degree at most three and weight 648 on eleven bits vanishes on an affine hyperplane, whereas T is [nonconstant on every affine hyperplane](factor512.md). The proof uses only the weight structure of T. No phase enters. With the [earlier exclusions](progress640.md) this gives

    wt T ∈ {656,664,…,1016}.

Throughout, m is the smallest weight of T on an affine hyperplane, U is a ten-bit section of weight m, and r is the smallest weight of U on a nine-flat inside its hyperplane. The [checker](check_nine648.py) verifies every numerical statement below.

## Tools

**Divisibility.** A word of degree at most three has weight divisible by 8 on ten bits and by 4 on nine, eight, or seven bits. On six bits the weight is even. This is the [monomial expansion](nine632.md), or McEliece's theorem. A word of degree at most two on nine bits has weight 0, 256, 512, or 256±2^(8−h) with 1≤h≤4, a multiple of 16.

**Peaks.** Let a word of weight s have all hyperplane sections of weight at least μ, with equality somewhere. Its nonconstant Walsh coefficients have magnitude at most 2s−4μ, with equality somewhere. A nonconstant coefficient of a hyperplane section is half the sum or difference of two nonconstant coefficients of the whole word, so it obeys the same bound. Thus the nonconstant coefficients of U are bounded by

    P = min(2w−4m, 2m−4r),

and so are those of every nine-bit section of U.

**Variance.** The [comparison](nine632.md) on N points says that a word of degree at most three, weight s, and nonconstant peak at most p satisfies

    (M−N/8)(N/4−M)+(7N/8)(3N/4)/N ≤ p²(1−M/N),    M=(N−2s)²/N.

**Small weights.** By the [Kasami–Tokura theorem](cubicfactor.md), a nonzero word of degree at most three on n bits with weight below 2^(n−2) is affinely equivalent to x₁(x₂x₃+…+x_(2μ)x_(2μ+1)) with 2μ+1≤n, of weight 2^(n−2)−2^(n−2−μ), or to x₁x₂x₃+x₄x₅x₆, of weight 2^(n−2)−2^(n−5). We call these the factor type and the triples type. The second is δ(x)+δ(y) in suitable affine coordinates, where δ is the indicator of zero on a triple. The weights are

| n | Factor type | Triples type |
|---:|---|---:|
|10|128, 192, 224, 240|224|
|9|64, 96, 112, 120|112|
|8|32, 48, 56|56|
|6|8, 12|14|

**Zero flats.** Suppose a lightest hyperplane section of a word f has weight μ and is of factor type. It vanishes on a flat G of codimension two. Each of the other three translates of G forms a hyperplane together with G, so it carries weight at least μ. Hence wt f≥3μ. If f has degree at most three, its restrictions to the three translates have degree at most two. Indeed with labels a,b for the translates, f=aA+bB+abC, where A,B have degree at most two and C is affine.

**Sign sums over extra bits.** Let g be a word on a block of bits t, and let R be quadratic or lower on t and on n further bits e. Let 2k be the rank of the polar of R on e. Choose a basis of e in which the first 2k bits form k nonsingular pairs and the others are free of e-quadratic terms. Translating each paired bit by an affine function of t removes its mixed and linear terms and changes R by a quadratic on t. The remaining n−2k bits occur as eᵢAᵢ(t) with Aᵢ affine. Summing over e gives

    Σ(−1)^(g+R) = 2^(n−k) s,

where s is the sign sum of g+Q over the affine flat Φ={Aᵢ=0 for all i}, for some Q quadratic or lower on t. If Φ is empty the sum is zero. Otherwise Φ has codimension ℓ≤n−2k. If k=0 and some Aᵢ is nonconstant, translation by eᵢ shows that the coefficient at the nonzero frequency given by the linear part of Aᵢ has the same magnitude as the sum.

For g=δ(x)+δ(y) on six bits and for g=δ(x) on three bits the checker computes the set of all such s for every affine flat Φ and every Q, by exhaustion. It also evaluates 6000 random words of each kind directly and finds every sum in the predicted set. For the six-bit coset on the whole space the sums are exactly ±4, ±12, ±20, ±28, ±36. They are 4 modulo 8 because the two cubic monomials are complementary. On flats of dimension four or five the sums are divisible by four.

## Below 256

Suppose m<256. The section U is of factor type or of triples type.

In the factor type T vanishes on a nine-flat and the other three translates carry words of degree at most two on nine bits. Their weights are multiples of 16 and sum to w. But 648 is 8 modulo 16.

In the triples type m=224 and U=δ(x)+δ(y), with four further bits e. The parallel section is U+R with R quadratic or lower, of weight 424 and sign sum 176. By the sum formula 176=2^(4−k)s. For k=0 this needs s=11 on a flat of dimension at least two, where every sum is even. For k=1 it needs s=22 on a flat of dimension at least four, where sums are divisible by four. For k=2 it needs s=44 on six bits, exceeding 36. Equivalently there is no word of weight 10 in RM(3,6), which the checker confirms from the weight enumerator through the MacWilliams identity.

## The first cut

Now m≥256, and m is a multiple of 8. The variance comparison with N=2048, s=648, and p=1296−4m fails from m=304 on. For the remaining m, the peak bound 2m−4r≤1296−4m and the variance comparison on U with N=1024, s=m, and p=2m−4r leave the following ranges.

| m | Range of r | Outcome |
|---:|---:|---|
|256|60–120|r=64, then weights 192, 192, 200|
|264|72–116|none|
|272|84–116|triples, six-bit sum 24|
|280|96–120|triples, six-bit sum 22|
|288|108–124|triples, other section 8·45|
|296|120–128|r=128, third cut|

For r<128 the lightest nine-bit section V of U is of factor type with r in {64,96,112,120}, or of triples type with r=112. The zero-flat argument inside U gives m≥3r in the factor type. This leaves only m=256 with r=64. In the triples type V has magnitude 96 at the fourteen frequencies that are nonzero on exactly one triple. Hence 96≤P≤2m−448 and m≥272. At m=296 the range excludes 112, the value 120 is of factor type, and 124 is not a weight.

**m=256, r=64.** The section V is the indicator δ(x) of a six-flat inside a nine-flat F₀. Each of the other three translates of F₀ forms a hyperplane with F₀, so it weighs at least 192, and its weight is a multiple of 8 because the hyperplane weight is. The three weights sum to 584. They are therefore 192, 192, and 200. Each translate carries δ(x)+Q with Q quadratic or lower on nine bits. For weight 200 the sign sum is 112=2^(6−k)s. The only integral cases are k=2 with s=7 on a flat of dimension at least one, which is even, and k=3 with s=14 on three bits. Neither occurs.

**m=272, 280, 288 with r=112.** Here V=δ(x)+δ(y) on nine bits with three further bits e, and the parallel nine-bit section of U is V+R′ with sign sum 736−2m, that is 192, 176, or 160. By the sum formula this is 2^(3−k)s. For k=1 it would need s equal to 48, 44, or 40, exceeding 36. For k=0 a nonconstant coupling repeats the magnitude at a nonzero frequency, but P is at most 96, 112, and 128 respectively. A constant coupling equal to one would make the sum vanish. So R′ ignores e, and s is 24, 22, or 20 on six bits. Only 20 is 4 modulo 8. This excludes 272 and 280.

At m=288 the word U depends only on x, y, and its own label. The parallel ten-bit section U′=U+R has weight 360 and sign sum 304. The derivative of U′ along a bit of e is affine. If it is nonconstant, the magnitude 304 recurs at a nonzero frequency of U′, contrary to the bound 1296−4·288=144. If it is the constant one, the sum vanishes. Thus U′ ignores e and is eight copies of a seven-bit word of degree at most three, of weight 45. Such a weight is a multiple of four.

## The third cut

**Lemma.** Let V have degree at most three and weight 128 on nine bits. Then some affine hyperplane meets the support of V in at most 32 points. Equivalently V has a nonconstant Walsh coefficient of magnitude at least 128.

*Proof.* Let μ be the smallest hyperplane weight. If μ=64 then every hyperplane carries exactly half of the support, every nonconstant coefficient vanishes, and (−1)^V is constant. So μ<64, and if μ>0 the lightest section is of factor type with μ in {32,48,56} or of triples type with μ=56. In the factor type 128≥3μ, so μ=32. In the triples type the section has a nonconstant coefficient of magnitude 4·12=48, while the peak of V is 256−4·56=32. ∎

Let m=296 and r=128, and let V be a nine-bit section of U of weight 128. Its nonconstant coefficients are bounded by P=2·296−4·128=80, contrary to the lemma. This completes the exclusion.

## Controls

The same procedure, run at other weights, leaves no case at 600, 616, and 632, in agreement with the [second cut](nine632.md). It leaves cases at 592, 608, 624, 640, and 656. At 640 these are the factor types with m=128 and 192, the triples type with m=224, the boundary type m=256 with weights 64, 192, 192, 192, and the case m=288 that the [Parseval comparison](boundary640.md) removes. This matches the [classification at 640](progress640.md). The checker also evaluates the comparisons on two of the eleven boundary words at 640 and on both words at 592, recomputing m and r from their Walsh transforms.

As a test of the lemma's argument, the checker verifies its six-bit form over all affine classes: each of the 4220 words of weight 16 obtained from the six classes of cubic forms and all quadratic corrections has a hyperplane section of weight at most four.

## Verification

Run with NumPy 2 or later and assertions enabled. The run takes about two seconds. The [recorded output](nine648_checks.txt) is reproduced by

    bash verify_nine648.sh

An optional argument to the checker gives another weight, for example **python3 check_nine648.py 656**, and prints the cases that this procedure leaves there.
