# The cubic residue has weight at most 952

After the [p=0 exclusion](upper76end.md), the only possible degree-nine cubic phase at w=960 has p=512. We eliminate this branch by two short Walsh arguments. This proves **w≤952** in the genuinely cubic case. We use the [bounds at 960](upper960.md) and the [defect identity](phase576.md).

## The four exceptional points

Write S for the set where T=0 and B=1, so b=|S| is four or six. The Gram matrix of coordinate evaluations on S is Ξ of rank two, and the constant evaluation is orthogonal to all affine evaluations by degree. In particular the points of S sum to zero over the binary field.

If b=6, the affine span has dimension at most four by that relation and at least four since six distinct points of a three-flat cannot sum to zero. Indeed the two omitted points would then sum to zero. Thus the span of affine evaluations on S has dimension five, its radical has dimension at most one, and its Gram rank is at least four. This contradicts rank two.

Hence S is a translate of a two-plane. Its direction is V=im Ξ, since summing products of linear functions on this plane gives the alternating pairing of their restrictions to the two directions. Write R for the annihilator of V, of size 512.

## Even defect 424

Let u,v be half the sum and half the difference of the two time-domain signs, so that Y₀=hat u/4 and Y₁=hat v/4. Here and below hats denote unnormalized Walsh transforms. Put X=Y₀/2. Since

    d₀ = 420 + 3b/4 + j/2 + z₀,

with z₀≥1 counting zeros of Y₀ and j counting positions of magnitude two on T=1, the case d₀=424 requires z₀=1 and j=0. Denote the unique zero by Z. As an exact integer identity, taking T as an indicator,

    X² = 16 − 7T − 12·1_S − 16·1_{Z}.

Indeed X has magnitude three on T=1 and magnitude two on S, with magnitude four on the remaining nonzero positions. Since X=hat u/8,

    hat(X²)(a) = 32 Σₓ u(x)u(x+a).

This is divisible by 64 for every a≠0 by pairing terms. For a outside R the indicator of S has zero transform. Write χ_Z(a)=(−1)^(a·Z). We obtain

    7 hat T(a) + 16χ_Z(a) ≡ 0 mod 64.

Thus H=hat T/16 satisfies H(a)χ_Z(a)≡1 mod 4 there. The sum of Hχ_Z over all frequencies is 128T(Z)=0. Its sum on R is 32 times the sum of T on Z+V, hence nonnegative. Consequently the sum outside R is nonpositive. Every integer y congruent to one modulo four satisfies y²+2y≥3. Summing gives

    Σ_{a outside R} H(a)² ≥ 3·1536 = 4608.

But Parseval gives Σ H²=2048·960/256=7680 and H(0)=60, leaving at most 4080 outside R. This excludes d₀=424.

## Even defect 426

The [spectral bound](../spectral/cubic.md) gives d₁≤448−7·426/8=75.25. Since c is 100 or 102 and d₁=3c/4+z₁ with nonnegative integer z₁, we must have c=100 and d₁=75.

Consider the signed integer word

    g = hat r/32 − 2v.

Its odd positions are exactly those of hat r/32. This is an affine nine-flat L because the binary digit is quadratic of rank two and weight 512. Indeed it has no linear part on the radical as it is unbalanced, and it is one on just one point of the two-dimensional quotient. By Parseval and the [correlation and support identities](../spectral/cubic.md),

    Σ g² = 4096 + 4(1024+d₀/2) − 16(d₀+d₁+32) = 516.

The odd positions already require 512, and raising an odd magnitude from one to three costs eight. Thus g has magnitude one on L and exactly one further nonzero position y outside L, of magnitude two.

But hat g=64r−8Y₁ is divisible by eight everywhere. Choose a character χ constant on L with value ε and taking the opposite sign at y. If its label is h then

    hat g(h) − ε hat g(0) = −2ε g(y) = ±4,

a contradiction. This excludes the last possibility at 960. The next lower cubic weight is at most 952 by divisibility.
