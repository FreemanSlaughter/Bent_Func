# A vanishing five-variable polar at switched u=512

At weight 548 with biased t, nonzero v and u=512, assume H is nonzero. We prove that **on R=0 the word K is affine in the five e coordinates complementary to α**. This uses the [switched notation](switchzero548.md) and covers every weight of V.

Let s=v·y. On each s level the condition M=0 cuts out one of two complementary e sets defined by a nonsingular quadratic with the polar of L. In affine e coordinates (α,π), where π has five bits, write Cᵧ for the weight of K on α=Q at a given y and C for their sum. Write dᵧ for the weight of D on M=0 at that y. All other subscripted counts below are local as well. We have

    Eᵧ=7(kᵧ+pᵧ)+6(dᵧ−iᵧ)=6Cᵧ+kᵧ+pᵧ+6d₁,ᵧ+6iᵧ,

where d₁,ᵧ counts D on M=0,R=1.

## The budget and two parity facts

We need E≤424. For wt V below 224 the [weight classification](higher548.md) gives only 128 and 192. Use W≥46 from the [transverse flat estimate](flat548.md) and its [extension](plane548.md) in E+6W≤700. For wt V≥224 the [second budget](pure448.md) with the one exceptional position gives

    E+6 wt V ≤ (192n+6912−56·1024)/32 + 16 ≤ 1608.

Thus E≤264 there.

For each y the support of D on M=0 has odd size and the same vector sum e* in the six e coordinates. Indeed D differs from δ by a cubic or lower word. The parity is the top coefficient after multiplying by 1+M, namely one from σ₄σ₂. For a vector coordinate, changing y changes D only by a quadratic or lower word in e, which even multiplied by 1+M and a coordinate has degree below six. Changing the level of M does not change the vector sum since D times a coordinate has degree at most five.

Consequently d₁,ᵧ has parity Q(y)+α(e*) by testing that affine bit on the odd support. The local count Cᵧ is even since K on five bits has degree at most three. As K=F₀+D on M=R=0 we get

    kᵧ+pᵧ ≡ 1+d₁,ᵧ mod 2.

At least six y have each value of Q. Summing gives k+p≥6 and k+p+6d₁≥46. Hence 6C+46≤424. In particular C≤63. A nonzero pure π cubic in K would contribute at least four to C on every y, impossible.

## The marked y values

Since K+A has degree at most three, the π polar on α=Q is an affine map of y plus Q times a constant vector. If nonzero, each nonzero scalar component has weight at least six and the next possible weight is eight. Every nonzero polar costs at least eight in Cᵧ. Thus there are exactly six marked y where the polar is nonzero. Indeed distinct weight-six supports have union at least nine since their symmetric difference has weight at least six. The marking bit is Q plus an affine word, of weight six. Its support splits two and four across the two s levels by the four-bit nonsingular quadratic spectrum. On the ten unmarked y the affine π sections of K must vanish on R=0 since an extra sixteen is unaffordable.

On unmarked y we therefore have Eᵧ=6dᵧ+kᵧ+pᵧ. On marked y we have Eᵧ≥6Cᵧ+kᵧ+pᵧ. In particular

    424 ≥ E ≥ 6(C + Σ unmarked dᵧ) + 6.

Call the s level on which e* belongs to M=0 the first level. Its minimum dᵧ is one. On the second level dᵧ≥3 since a singleton would have to equal e*. Thus at least eighteen unmarked ones are required. Six unmarked y on the second level would require at least 22 and violate the last inequality. So the first level has six unmarked y and the second has four. Also C=48, since a nonminimum marked quadratic would have weight at least twelve, adding at least four. The sum of unmarked dᵧ is at most 21. Thus at least five unmarked y on the first level give the same singleton e*, and at least three unmarked y on the second have dᵧ=3.

## Propagating the singleton

For fixed y write D as a common quartic and cubic in e plus a quadratic or lower word. The variable quadratic part is affine in y by total degree of D+δ. The five singleton sections agree on the entire corresponding M=0 level. Every quadratic or lower word vanishing on this level has polar zero or that of L, by the [six-bit table](check_label548.py) after translation of e. Hence the variable polar modulo the polar of L is constant on five points of the first s hyperplane. These span that hyperplane since it has eight points. By affinity the polar modulo L is constant separately on both s levels. Thus on each level any two D sections restricted to M=0 differ by the restriction of an affine e word.

Every nonzero such affine restriction has weight at least twelve by the quadratic spectrum. Comparing with the unmarked sections just found, the two marked y on the first level have dᵧ=1 or dᵧ≥11. The four marked y on the second level have dᵧ=3 or dᵧ≥9.

On each marked y we have both Eᵧ≥6dᵧ+kᵧ+pᵧ and Eᵧ≥48+kᵧ+pᵧ, with kᵧ+pᵧ≥8−dᵧ by the relation defining Cᵧ. Thus each marked first-level label costs at least 55 and each marked second-level label at least 53. Altogether

    E ≥ 6·18 + 2·55 + 4·53 = 430,

a contradiction. This proves the asserted vanishing.
