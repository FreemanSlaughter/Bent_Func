# Weight 512 with a linear factor in the cubic part

In degree nine, at wt T=512 even the **homogeneous cubic part** of T cannot have a linear factor. All references to leading parts use alternating forms over the binary field.

Suppose the cubic part is z times a quadratic form. On z=0,1 the two restrictions of T are quadratic or lower and nonconstant by the [affine-factor exclusion](factor512.md). Each thus has weight at least 256, so each is a minimum word, the indicator of an affine eight-flat in ten variables. The planes of defining covectors are disjoint. Indeed if a nonzero covector were shared, its values on the two flats would give an affine function of z there. This would put the support of T in a hyperplane. We can therefore write

    T=(1+z)x₁x₂+z x₃x₄.

Use the notation Y₀,Y₁,B,C,b,c of the [four-section comparison](planes448.md). Write U,V for the phase polars on z=0,1, so U+V=x₁x₂+x₃x₄. On the two ten-bit slices, the fourth parts of B are both D for the same D, and those of C are D+Γ(U), D+Γ(V). In fact the two restrictions of T are single pairs, with zero divided square, and the common fourth coefficients of the Y words agree modulo eight.

## Six inactive sections

On z=0 take each nonzero n in the plane spanned by x₁,x₂ and choose the level opposite the value on x₁=x₂=1. Do the same on z=1 with x₃,x₄. Write aₙ for the weight of B on each such inactive nine-flat. Every inactive point is counted exactly twice, so Σ aₙ=2b. For each n compare this B section with all four C sections given by fixing z and n. The restricted half-ranks are i′,i′,j′,j′ where i,j are the original half-ranks and each drops by at most one. Each aₙ is bounded below by the [same comparison table](planes448.md) evaluated at c and z₁, the number of odd positions with Y₁=r.

The [checker](check_split512.py) first takes the weakest table over these rank drops, multiplies it by three to bound b, and applies the [two-slice spectral bounds](cubicfactor.md) with

    d₀≥225+3b/4,       d₁=3c/4+z₁,       c≥48.

Here d₀ is even, and the last inequality is the [minimum exclusion](../spectral/minimum.md). The table caps z₁ at 80 as before. The only outcome is rank eight on both sides, with disjoint Walsh supports. Thus the two radicals have intersection dimension s=1 or 2 and

    3(b+c)/4 + z₁ ≤ 255.

Keep the two ten-bit C weights d,e. We use their [individual zero counts](cubicfactor.md), the bound c−de/512≥120 from the no-factor argument there, and the [projection bound](cosets.md)

    56η ≥ 1536−3c−4z₁,    η=2(480−d₀−d₁).

Increasing z₁ past the table cutoff only tightens this comparison.

* For s=1 at least two n have a rank-eight restriction for at least one polar. Otherwise the radical of U would annihilate all four covectors, hence lie in the radical of V too. A nonzero linear functional on a binary plane is one on two of its three nonzero points. The restriction to ker n preserves rank exactly when n is outside the polar image.
* For s=2 choose a common direction h ignored by the phase after sign normalization. The phase on the quotient is bent as in the [two-direction proof](cubicfactor.md). T ignores h since the common radical is in the kernel of U+V. The [odd-side moment](cubicflat.md) gives 18η≥4d₀−128 after dropping nonnegative terms. Hence 30b+27c+36z₁≤8408.

The resulting bounds are c≥256 in both cases, b≤84 when s=1 and b≤49 when s=2.

## The common fourth part

If D is zero or a volume, both d,e are at least 160 by the [rank-eight Gram comparison](../degree10/elliptic_one.md). Indeed on each nonsingular eight-space the degree-two multiplication rank is at least 28−6=22 and the linear rank is eight, since a linear factor would equate a rank-six divided square to a volume or zero on a hyperplane. This gives 4(2+16+22)=160. Thus b≤20 and all six aₙ vanish by the quartic minimum 32. The restrictions of B are supported on their respective active flats. In particular on z=0 we have B=x₁x₂P, where P is quadratic or lower, and D is divisible by all four x covectors. Hence P has rank at most two. Correlate Y₀ against the sign of P on that active eight-flat. The absolute correlation is at most 2·512 by the normalized Fourier absolute sum of the sign and the transform bound for Y₀, also valid after restriction. At active positions the signed values are −6 or 2. Thus at least (6·256−1024)/8=64 occurrences of 2 are needed. Their cost of 32 exceeds the available 255−3·320/4=15.

So D is nonzero and not a volume. At least one aₙ vanishes, since 2b≤168. Every such n divides D, by restricting to ker n. There are at most two independent such factors, as three would force a volume. Hence at most three zero sections and 2b≥3·32. This implies c≤292. In a zero section both polar ranks must drop to six. Otherwise the corresponding four C restrictions have total weight at least 2·92+2·64=312 by the fourth parts. In particular d,e≥128.

## How a zero section determines D

Consider a polar U whose C weight is below 152. At least one of the two polars has this property. For any n with aₙ=0, both nine-bit restrictions of this C word have fourth part the divided square of a rank-six polar. Their weights are at least 64 and below 88. By [radical invariance](last448.md), both ignore the radical of the restriction of U. Thus C ignores the full radical of U, so D uses only covectors in the image of U. It also ignores a direction ξ satisfying contraction i_ξ U=n, since n(ξ)=0 and ξ lies in the restricted radical. Taking the top part of this difference gives

    i_ξ D = n∧U.

If a second independent mask m gives a zero section, then m divides D as well. We must have m(ξ)=1. Otherwise m divides n∧U, impossible since U modulo n has rank six. Contracting m∧D=0 now gives

    D=m∧n∧U.

In particular D uses the full eight-dimensional image of U. Indeed n,m form a nonsingular pair in that image under the inverse polar, leaving a rank-six form on the complement.

If c≥280, we have b≤60, so at least three aₙ vanish. They must all come from the same plane since three independent factors are impossible. Use any two of them as n,m above. For every mask from the other plane the restriction of D is the product of n,m with a form of rank at least four modulo them, since cutting the remaining rank six by one covector loses at most two. It is nonzero and not a volume. Thus all three other aₙ are at least 48 by the minimum-weight gap, giving b≥72, a contradiction.

Consequently c≤276 as c is divisible by four. Now both d,e≤148, so the contraction argument applies to both polars.

* At s=2 the bound 2b≤98 forces at least three zero sections. Two independent masks n,m from the same plane give m∧n∧U=m∧n∧V. But m∧n∧(U+V) is the volume on the four x covectors.
* At s=1 two independent zero masks would force the image of U and that of V both to equal the support space of D. Thus there is just one zero section. D uses only covectors in the intersection of the two images. For each of the at least two masks outside one image, restriction therefore preserves the nonzero non-volume type of D. Those aₙ cost at least 48 each and the other three positive sections cost at least 32 each. This gives 2b≥192>168.

This excludes every weight-512 residue whose cubic part has a linear factor. The general weight-512 case is still open.
