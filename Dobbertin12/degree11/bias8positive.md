# Positive C without a pure x cubic at rank eight

Use the [biased rank-eight notation and budgets](bias8half.md) at 560 with u=256. Thus R=Q is supported on the last of the four y labels. Assume W≠0 has zero pure cubic part on x. We exclude **C>0** under these assumptions. The [checker](check_bias8positive.cpp) uses only integer comparisons.

Call the first three labels ordinary. On label i write Kᵢ,Wᵢ for the restrictions on x and cᵢ=wt Kᵢ. Since K+W is quadratic or lower, all the restrictions are quadratic or lower with polars differing by a common offset. Each list of four polars sums to zero because the full words have degree at most three. Thus C is a sum of three quadratic weights, each zero, 64, 96 or at least 112. Call an ordinary label marked when cᵢ>0.

## Lower bounds on O

We use E≥6(C+d₃), where d₃ counts D ones on M=0 at the last label. Indeed, on each ordinary label, put kᵢ=wt(A on M=0), hᵢ=wt(Kᵢ on M=1), aᵢ=wt(AKᵢ on M=0). Then

    E = 6d₃ + Σᵢ [7kᵢ + 6(cᵢ−aᵢ) + hᵢ].

This follows by D=A+K on R=0. On the last label D=b plus a quadratic or lower word. The checker verifies d₃≥10, and d₃≥20 if s=1 on that label.

At C≥96 the [second budget](bias8half.md) gives

    wt V ≤ (2040−6·106)/6 = 234.

Thus O≥44 by the small-weight argument there. At C=64 the same bound gives wt V≤266.

When there is exactly one marked label, the four W polars consist of two copies each of two polars, differing by the marked polar. At C=96 both cannot be nonzero since that would require wt W≥256 and wt W≤wt V. Thus two labels have rank four and each costs at least 26 in O. Indeed on L=0 each W one costs at least one except possibly on

    I = {x : L=0, b=1},

the ten points from [the balanced proof](j8balanced.md). Also 2 wt(Wᵢ on L=0) = wt Wᵢ + wt(Wᵢ+L)−120 ≥ 96+96−120, since L has rank eight. Thus O≥52.

At C=64 we show O≥44, with O≥59 unless V is the graph of an affine z over two parallel six-flats on distinct labels.

* If both W polars are nonzero, all four ranks must be two, since three weights 64 and one 96 already exceed 266. A rank-two word of weight 64 costs at least 21. Indeed the preceding identity gives at least (64+112−120)/2=28 ones on L=0 and its six-flat meets I in at most seven points. This uses affine independence of any nine points in I. Higher rank-two weights cost at least (128+112−120)/2−10=50.
* Otherwise two labels have rank two and two are affine. A nonzero affine word costs at least (128+120−120)/2−10=54. So the only remaining possibility is two words of weight 64 and two zero words. This gives O≥42 before counting any extra points where V₀=V₁=1. If wt V≥192 there are at least 32 such double points. If they only occur on the two occupied labels of W, we have O≥2·28+32−2·10=68, since each double point contributes at least one outside I. If they occur on a zero label of W, the word V₀ there is quartic or lower. With only one nonzero double-point word among these two labels it is cubic or lower by the common fourth part. Its contribution is at least 32−10. With two such words each contributes at least 11, since weight 16 gives a four-flat meeting I in at most five points, and higher weights are at least 24.
* The only other weight is 128 by the Reed–Muller gap. This gives an affine seven-flat projecting injectively onto the support of W, since W≠0. The two six-flats are parallel by equality of their polar volumes. Here O≥44 by the [seven-flat calculation](j8balanced.md), or directly by the two-label test below.

## Signed comparison

Write Xⱼ for the eight-bit unnormalized transform of (−1)^(b+g) on L=j, extended by zero. Here g is the common x quadratic correction of A to B. As in the [earlier scan](bias8half.md) enumerate 12,346 graphs g up to permutation. Denote the slope of the correction on label i by zᵢ. The three ordinary slopes are free and the last is their sum. At sᵢ=j we have the lower bound

    kᵢ ≥ vᵢ = (136−16j−|Xⱼ(zᵢ)|)/2.

On the last label put p=s₃. The active mask U lies entirely on this label so

    Δ = 64(136−16p)−16 Σₜ (|Xₚ(t)|−16)₊.

Its minimum is at least 32·78. For each x frequency t take the three numbers X_{1−sᵢ}(t+zᵢ) on ordinary labels. The sum of the absolute values of their four signed sums up to overall sign is independent of constant choices. Summing over t gives the odd test's absolute spectral sum. Subtract this from 36 wt(TM) to obtain P.

Define

    N = H(n,ℓ,256)/32 − Δ/32 − 6·44 − 6(10+10p) − 7 Σᵢ vᵢ.

Combining the odd test with (1) in the earlier proof gives

    8N ≥ 48(O−44) + 48 Σᵢ max(hᵢ,cᵢ−vᵢ) + max(8h,P),   h=Σᵢ hᵢ.

Indeed cᵢ−aᵢ≥max(hᵢ,cᵢ−kᵢ), and raising a kᵢ above its floor cannot lower the combined cost.

Up to permutation of ordinary labels use the s patterns 0000,1111,1001,0110. Try the slopes in order of increasing vᵢ, stopping when N becomes negative after giving the unassigned slopes minimum costs. Interchangeable labels use increasing mask order, allowing equal masks.

The checker uses the following comparisons, writing v for the largest vᵢ and v′ for the sum of the largest two. The columns bound O, Σ max(hᵢ,cᵢ−vᵢ), and h from below.

| Marked labels | O | Sum | h |
|---|---:|---:|---:|
| Two, both 64 | 44 | max(48,128−v′) | 48 |
| Two, other | 44 | max(0,160−v′) | 0 |
| One, at least 112 | 44 | max(0,112−v) | 0 |
| One, 96 | 52 | max(28,96−v) | 28 |
| One, 64 | 44 | max(24,64−v) | 24 |

At 64 the support is a six-flat, where L has rank at least four, giving hᵢ≥24. At 96 the polar rank is four, and comparison with L or L+1 gives 2hᵢ≥96+96−136. Three marked labels already give C≥192, excluded by E≥6(C+d₃) and the Δ floor.

The first four rows fail throughout. For the last row the largest slack, in units of four in the original budget, is 680. Thus O≤44+⌊680/48⌋=58 and V has the two-flat graph form.

## The two six-flats

For each six-flat H₀ in an occupied label the minimum cost over affine graphs is

    32 + (Σ H₀(1−L)(1−2b) − max |hat(H₀ L (1−2b))|)/2,

as in [the balanced calculation](j8balanced.md). The term LQ only changes a constant on L=1. The checker enumerates every two-dimensional normal space by its two least nonzero normals and tries all four cosets. Fourier sums on a coset are obtained by averaging the four shifted coefficients with its character signs. Exactly 120 normal spaces have minimum below 30. For each, one coset costs 22 and all others cost at least 42. Thus both occupied labels use that same light coset. In particular W has zero sum over the four labels.

The marked K word has the same normal space by the polar relation. As K+W is quadratic or lower, the sum of its restrictions over four labels is constant. Thus K₃ is the marked word or its complement. For each possible marked label the checker tries all 120 normal spaces and four cosets for that word, using the exact hᵢ. On the marked label, test both constants to minimize 7kᵢ+6(cᵢ−aᵢ). On the last label D=A+K+L and the LQ term of A cancels. Hence d₃ is bounded below by the minimum on L=p of b+g with last slope, plus the marked coset indicator, trying either constant. Again all these counts use the same four-coefficient average.

Only eight records remain. Their slack in units of four is at most 96, leaving at most 384 in the original energy inequality.

## A spectral test on the ten exceptional x points

Put r=(−1)^T and let rᵢ denote its restriction by the indicator of I×all four labels, extended by zero. Write h=hat(r)/32 in this paragraph, so h takes values ±1. At each core frequency write ξ and c for the **normalized** transforms of X₀+X₁ and Z₀+Z₁ in the channel notation. They are zero or signed units, exactly one nonzero. In the [active charge calculation](aff528.md), the reserved Z charge and the signed active X term together contribute at each frequency

    64(1−hc) − 4 hat(U) ξ.

Its minimum is min(0,64−4|hat(U)|), exactly the optimization used for Δ. Thus an ideal c equals h below threshold 16, zero above it, and either value at a tie. For all eight records the checker finds that every nontie magnitude differs from 16 by at least eight. Consequently each unit of distance of c from the ideal choices costs at least 32. This includes the wrong sign at a tie.

The checker evaluates the minimum ideal value of Σ c hat(rᵢ), choosing the cheaper of the two terms at a tie. It is **1232** in each record. Only eight-bit transforms are needed. Indeed r factors as the sign of L and the y sign of Q+s, the latter with four coefficients of magnitude two. The product h hat(rᵢ) is independent of y frequency and equals twice the product of the transform of (−1)^L divided by sixteen and the transform of its restriction to I. Also |hat(rᵢ)|≤20. Hence the actual correlation satisfies

    Σ rᵢ(Z₀+Z₁) = Σ c hat(rᵢ) ≥ 1232−20·384/32 = 992.

On I each label has J=1 for both z values. The signed template entries there are 5 and −3 in some order. At full magnitude |Z−r|=12 the signed entries rZ are 13 or −11. When W is zero they have sum 2 by the V parities, and when W is one their sum is at most 26. There are at most twenty W ones on these forty indices since only two labels are occupied. Each departure from full magnitude costs 128 beyond the baseline J charge in (1), and changes the sum by at most sixteen. Therefore the same correlation is at most

    40·2+20·24+3·16=608.

This contradiction completes the exclusion.

Compile with GNU C++17 and assertions enabled.

    g++ -O3 -std=c++17 check_bias8positive.cpp -o /tmp/positive
    /tmp/positive
