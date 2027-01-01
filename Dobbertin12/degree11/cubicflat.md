# Excluding the remaining minimum cubic residue

We continue the [plane comparison](cubicplanes.md) and exclude the type (k,l)=(2,3). Together with [the earlier reduction](../spectral/smallT.md) this leaves **no cubic-phase candidate with wt T=256**. The argument below concerns this weight only.

As before T indicates z=0. Write the other variables as x of length four, u of length three and one bit h. We may take

    q=P(x)+z·u+T(z),     P=x₁x₂+x₃x₄,     r=(−1)^q.

Indeed terms in z of degree at most two can be absorbed by shifting u and by affine terms. Multiplying the spectra by a character and an overall sign removes affine terms of q. Together with the frequency translation placing T this preserves the sign-function inversion, and there is still a zero of Y₀ off z=0.

Write B=(Y₀−2T)/4 mod 2, C=(Y₁−r)/4 mod 2, b=wt(B off z=0), c=wt C. Then c≥96 by the sum over z. B and C+TP have degree at most four. To see this, expand r modulo eight as the product of 1−2M for the monomials M of q. Only a product of T with a term of P contributes degree above four. In particular the terms of degree at least four in r do not involve h. The fourth-order coefficients of Y₀ and Y₁ agree modulo eight. Thus, writing Δ for the binary difference in h,

    D=ΔB,    E=ΔC

are ten-bit words of degree at most three and D+E has degree at most two.

## Moments on the support of the phase transform

Use unnormalized transforms. With the two time-domain signs above each eleven-bit argument let t,v be half their sum and difference, respectively. Then Y₀=hat(t)/4 and Y₁=hat(v)/4. Write H for the ten-bit Walsh matrix. On the ten coordinates other than h the sign r is bent, by summing first over u and then the two pairs of x. Write Hr=32s, where s takes values ±1. On eleven coordinates the transform of r is supported on the slice dual to h equal to zero, with values 64s. On that slice write t₀,v₀ for the restrictions and put

    δ=1−s v₀,     e=Σδ,     m=wt t₀.

Thus Σδ²=2e−m. From the [two defects](../spectral/coupled.md) and the correlation with r we have

    d₀+d₁=480−e/2,
    d₀=112+3b/4+j/2+z₀,     d₁=3c/4+z₁,

where j counts positions on z=0 with |Y₀|=2, z₀ counts zeros of Y₀ and z₁ counts positions with Y₁=r. In particular z₀≥1.

Put G=(9−rY₁)/4 in {0,1,2,3,4}, and let L be its sum over h. With K=diag(r) H diag(s), we obtain

    L=(4+Kδ)/8,     ΣL=512+4e,     ΣL²=256+36e−16m.

Indeed the sum of Y₁ over h is Hv₀/2, K has column sums 32 and KᵀK=1024 I. The parity of G is C, so ΣG²=4ΣL−3c−4z₁. Each pair in which both entries of G are odd contributes at least two to ΣL²−ΣG². There are (c−wt E)/2 such pairs. Substitution gives

    18e−16m ≥ 4d₀−128+c−wt E.

Next the sum of Y₀ over h divided by four is Ht₀/8, an integer word with parity T+D and squared norm 16m. Off z=0 this gives at least wt(D off z=0). On z=0 at any pair with D=0, the two entries of Y₀ are congruent modulo eight. They are either equal with absolute value six or at least one is an exception counted by j. The pair contributes nine in the former case and at least one in the latter. Hence

    16m ≥ wt(D off z=0)+9(128−wt(D on z=0))−8j.

Combining these estimates yields the necessary inequality

    12888−30b−27c ≥ c−wt E + wt(D off z=0) + 9(128−wt(D on z=0))
                       + 12j + 40(z₀−1) + 36z₁.                       (1)

Every term on the right is nonnegative.

## Strengthening the rank-eight comparison

For each nonzero three-vector n take B on n·z=1 and C on either parallel plane. Denote these words by A,R and their weights by a,d. The polar on either plane has rank eight since two coordinates pair with u and four x coordinates form two pairs. Its two-dimensional radical contains h. For all translations y the word A+R(·+y) has the prescribed divided-square fourth part. Recall from the [four-section argument](r10b45.md) that its weight is 184, 216 or at least 224, with both small weights forcing invariance along the radical.

Call a comparison light if a+d<224 when one word vanishes, or a+d<248 otherwise. We claim both words in a light comparison ignore the radical. Moreover the only possible unordered pairs with positive weights in a light comparison are

    (64,160), (64,176), (112,128).

The zero case follows immediately. In the positive case a,d are 64 or at least 96, and divisible by four. Suppose first that a sum has weight 184. Translate R to realize it and denote the sum by M. Along any nonzero radical direction the derivatives of A and R agree. On the nine-bit quotient this common derivative J is cubic or lower. If nonzero it weighs at least 64. On this quotient M has weight 92 and M+J weighs at least 92 by applying the [eight-bit minimum](quartic8.md) twice. Therefore at least 32 ones of J lie off M. Each requires a point off M with A=R=1 in the original space. There are at most (244−184)/2=30 such points.

If no sum has weight 184, the mean a+d−ad/512 is at most 244−64·180/512=221.5. Thus more than one eighth of the sums have weight 216. For any radical direction the two derivatives match on all these translations. If nonzero, their common weight is at most 2 min(a,d)≤244. The period group of a nonzero word has size at most its weight and a power of two, here at most 128. Matching translations form a coset of this group, which is impossible. This proves invariance in both cases.

On descending to eight bits, weights are even, so a,d are multiples of eight and sum to at most 240. If a,d≥96 the mean is at most 240−96·144/512<216. If the smaller is 64 and the larger at most 168, the mean is at most 232−64·168/512<216. Hence except for (64,176) we can realize the minimum. On the quotient we may therefore suppose the two words sum to the [symmetric word](sym1024.md) of weight 46. They overlap on at most (240/4−46)/2=7 positions off that minimum.

The [checker](check_cubicflat.py) restricts the 163-dimensional quartic space to the 210 outside positions. The kernel is generated by the minimum. After binary elimination the syndrome of an outside set is its indicator plus the restriction of the quartic determined by its pivot entries. Represent the quotient by even subsets of ten points modulo complements, parametrized by (x,parity(x),0). The outside positions are the four-subsets, as in the [splitting proof](split10.md). There is no singleton with zero syndrome. For two or more positions fix two four-sets by their intersection size under permutations. Split the remaining at most five positions into sets of sizes at most two and three and match syndromes by addition. For every nonempty realizable overlap, the two lifts have unordered weights (16,40), (16,44) or (28,32). The empty overlap forces a zero word. This proves the claim.

## Finite weight test

For each of seven normals the B weight a is paired with both parallel C weights u and c−u, where u≤c/2. For each c divisible by four from 96 to floor(12888/27), the checker lists all compatible u for each a using the preceding comparisons and the minimum-weight gap. Denote this list by U(a). The seven B weights sum to 4b. Enumerate nondecreasing lists of seven weights with nonempty U(a), retaining max a≤b and 30b+27c≤12888. No ordering by normals is required.

Mark an entry a if (a,u) is light for every u in U(a). For every marked normal, D vanishes on n·z=1, and E vanishes on at least one parallel plane. The following tests imply E=0.

* c<128, by the minimum weight of a nonzero cubic in ten bits.
* Some entry has (a,c−u) light for every u in U(a), so both C planes ignore h.
* At least four entries are marked and Σ min U(a)>4(c−128). Indeed four distinct normals span. Hence E could be supported at only one z-value, requiring at least 128 ones of C there if nonzero. The seven C planes missing that value have total weight at most 4(c−128).

For b>0 the checker retains 1140 unordered lists. Every one forces E=0. Thus D is quadratic or lower. For each list one of the following bounds gives wt(D off z=0)<128.

* b<128, or a marked a satisfies b−a<128.
* Four or more entries are marked, forcing no support off z=0.
* At least two entries are marked, leaving at most one nonzero z-value for D. At any nonzero z the B weight is at most b minus half the sum of the three smallest a. Indeed the three normals orthogonal to z count every other nonzero argument twice. This upper bound is below 128.

Consequently wt D<256, so D vanishes too. For all lists 12888−30b−27c<c+9·128, contradicting (1).

Finally if b=0, B is T times an affine word. Thus on z=0 the sign of B is an affine character up to sign. The corresponding Fourier coefficient of the Y₀ section has absolute value at most 512 by averaging its eleven-bit transform over the eight z frequencies. As Y₀ is −6 times this sign except for j positions where it is twice the sign, j≥128. On a plane off z=0 through a zero of Y₀ the whole word Y₀ is divisible by eight. Its zero indicator there is 1+Y₀/8 modulo two, of degree at most five by the integer coefficient divisibility of the Walsh expansion. Therefore z₀≥32. The checker verifies that 12·128+40·31, adding c when E=0 is forced, exceeds the left side of (1) for every remaining list. This finishes the exclusion.

Run the [standalone verifier](check_cubicflat.py) with Python 3 and assertions enabled.
