# Four-section bounds for the disjoint triples at weight 448

Continue the [cubic-phase reduction](../spectral/cubic.md). The last low-weight residue is the binary sum

    T(x,y,u)=δ(x)+δ(y),    δ(x)=[x=0],

where x,y are triples and u has five bits. The frequency-side words Y₀,Y₁ are on eleven bits, with Y₀ even and Y₁ odd. Write T=Y₀/2 modulo two, q=(Y₁−1)/2 modulo two and r=(−1)^q. The phase q has the same cubic part as T. Take

    B=(Y₀−2T)/4 mod 2,    C=(Y₁−r)/4 mod 2,
    b=wt(B on T=0),       c=wt C.

Here the integer term 2T uses the binary value of T. The word B+δ(x)δ(y) is quartic or lower, by expanding the binary sum in integers. C has degree six with sixth part x₁x₂x₃y₁y₂y₃. Indeed Yᵢ modulo eight has degree at most four, and the only degree-six term in r modulo eight comes from multiplying the two cubic terms in the sign expansion. In particular each u fiber contains an odd number of C ones, giving even c≥32.

Let z₀ count zeros of Y₀, z₁ count positions Y₁=r and j count positions with T=1 and |Y₀|=2. Use the [defects](../spectral/coupled.md) and the [cubic spectral identity](../spectral/cubic.md),

    d₀=196+3b/4+j/2+z₀,    d₁=3c/4+z₁,
    d₀+d₁=Σ v hat(r)/128−32,    wt v=1024+d₀/2,   v∈{0,1,−1}.

A zero of Y₀ persists under all normalizations, so d₀≥198 by evenness.

## A covering list of phase forms

We may make a linear change of variables common to both halves that preserves T. Independently, we may translate just the Y₁ half, by adding a multiple of the parity bit to the other coordinates. Multiplication by a signed character common to the halves allows us to ignore affine terms of q. Such modulations can change B on T=1 but preserve b and c.

Let 2k be the rank of the quadratic part on u. Split off its k nonsingular pairs, using shifts by linear forms in x,y to remove all couplings with those pairs. The remaining 5−2k free coordinates couple to x,y by a linear map of rank ℓ. In the kernel K of this map let p and b′ be the dimensions contributed by pure x and pure y vectors. By interchanging x and y take p≥b′. The residual dimension r′=6−ℓ−p−b′ gives a diagonal block. Indeed the two projections of the quotient inject into the quotients of the corresponding triples by their pure subspaces. Choosing bases on both sides puts K in the form

    x=(a,d,0),    y=(b₀,d,0),    lengths p, b′, r′ for a, b₀, d.

These changes preserve the two zero indicators. Thus the ℓ couplings, after a further change of free basis, are the r′ differences of matched coordinates and all the coordinates required to vanish.

Translating Y₁ on the two triples changes the pure x and pure y quadratic parts arbitrarily, by contraction of the two cubic volume forms. On K this removes every quadratic term except the products of pure x with pure y, since every other product uses coordinates jointly available on one side. A term whose quadratic part restricts to zero on K is a sum, up to affine terms, of products of coupling forms with linear forms, by taking a basis starting with the coupling forms. These products are absorbed by shears of the free coordinates. The remaining pure cross matrix reduces by independent changes of basis to s matched products. Thus it suffices to enumerate

    (k,ℓ,p,b′,r′,s),   0≤k≤2,  0≤b′≤p,  p+r′≤3,
    ℓ=6−p−b′−r′≤5−2k,  0≤s≤b′,

with nonnegative parameters. In the [checker](check_planes448.py) these six digits are concatenated.

For a fixed shape sort the absolute transform of r in decreasing order, with partial sums S(m). Then

    d₁ ≤ S(1024+d₀/2)/128 − 32 − d₀.

This bound decreases with d₀ since even the 1025th magnitude is at most 64 by Parseval. At d₀=198 the checker gives an upper bound of 282 on d₁ over all 71 shapes. Exactly 44 allow d₁≥24. Hence c≤376. For every shape the bound at d₀=458 is below 24, so d₀≤456 and b≤345.

## The 49 choices of two planes

Fix nonzero three-bit masks n,m. Use the four sections n·x=i, m·y=j on nine variables. The (1,1) section is inactive. There B is quartic or lower, of weight a. Each of the four C sections is quartic or lower, since the corresponding restriction of q has degree at most two. Write P for its polar and d for its weight. On identifying the parallel sections by any translation, the fourth part of the sum of that C section and the chosen B section is Γ(P), the exterior divided square. Indeed the fourth coefficients of Y₀,Y₁ agree modulo eight and do not depend on the two plane labels, since fifth coefficients of the full normalized Walsh transform are divisible by eight. The quadratic sign expansion contributes Γ(P) after division by four.

Each of a,d is even by Reed–Muller divisibility, and below 64 it is 0,32,48,56 or 60 by Kasami–Tokura. Use the following necessary comparisons for polar half-rank h.

* If h≤3 the mean over all translations gives a+d−ad/256 at least 0,0,32,64 respectively. These are the bounds for Γ(P) by reducing to 0,2,4,6 nonsingular coordinates. On six variables use the [evaluation Gram bound](r10pairs.md) giving 2+6=8, then multiply by eight for the remaining coordinates.
* For h=4, if one weight vanishes the other is 92,108 or at least 112. For positive weights a+d≥124 except possibly (32,80), (32,88) and (56,64) in either order. In the three exceptional pairs both words are invariant on the radical of P. These are exactly the [rank-eight bounds](cubicflat.md) applied after adjoining one dummy bit, which doubles both weights and preserves the fourth-part condition.
* The local contribution to z₁ is at least 8 for h=3,d=0 and at least 20 for h=4,d=0 by the [zero indicator argument](../spectral/zero.md) on parallel nonsingular subspaces. At h=4 and d=32,48,56 the respective bounds are 8,6,4. Indeed the low-weight classification gives at least 4,2,1 independent affine factors, respectively. For t such factors the 2^t−1 hyperplanes of opposite values of their nontrivial combinations each contain at least four zeros by the same argument on six-spaces. Each point is counted at most 2^(t−1) times. In all other cases use zero.

For a specified list of four half-ranks, total c and z=min(z₁,80), minimize a. For each trial a, the checker builds the minimum sum of the zero bounds for the four sections at total weight c, adjoining one section at a time. It accepts that a as a lower bound candidate if this sum is at most z. Clipping is harmless because each bound is at most 20. Denote the resulting minimum by a(n,m), with an empty list assigned 999. Use

    b ≥ max(max a(n,m), ceil(Σ a(n,m)/16)).

Every point with x,y both nonzero is counted 16 times and the inactive points with x=y=0 are omitted. Insert this lower bound for b in d₀≥197+3b/4, round d₀ up to an even integer, and apply the shape-dependent spectral inequality with d₁≥3c/4+z. The checker retains the following numbers of (c,z) pairs.

| Shape | Pairs | Minimum c | Maximum c |
|---:|---:|---:|---:|
| 050010 | 7 | 368 | 368 |
| 051000 | 116 | 32 | 368 |
| 041101 | 1157 | 32 | 368 |
| 131111 | 7 | 368 | 368 |
| 132101 | 7 | 368 | 368 |

## Exclusion of 041101

Here q ignores the last free coordinate h, and its sign is bent on the other ten, as checked by its transform. Also T ignores h. The differences D=ΔₕB, E=ΔₕC on ten bits have degree at most three since neither the lift of T nor the sign r uses h. Apply the [pair moment on the transform support](cubicflat.md) to obtain

    9528−30b−27c−36z₁ ≥ c−wt E.                                      (1)

Indeed with η=2(480−d₀−d₁) and M the weight of the even time-domain half-sum on the support of the phase transform, the argument there gives 18η−16M≥4d₀−128+c−wt E. Drop 16M and substitute d₀≥197+3b/4 and d₁=3c/4+z₁. This step uses just the odd-side pair moment and a bent phase on the quotient.

The right side of (1) is nonnegative. The checker finds that this leaves 256≤c≤290, b≥56, with a≥56 on every split where all four polars have rank eight. In particular b≤87. All 16 splits in which n,m both have low bit one are of this kind. Each inactive point occurs in at most eight of these (1,1) sections, except the 32 points with x=y=(1,0,0), which occur in all sixteen. Consequently

    16·56 ≤ Σ a ≤ 8b+8·32,

so b≥80 and at least one a is at most (87+32)/2<60. Thus some a=56, and (1) now gives c≤264.

For that split the rank-eight list forces all four d to be at least 64. Any d below 68 must equal 64, and the comparison (56,64) forces invariance along h, which is radical for every section. If c<264, at most one section has d≥68, and it has d≤71. Thus wt E≤71, below the cubic minimum 128 on ten bits. Now E=0 contradicts (1), whose left side is at most 216. If c=264, (1) requires wt E=c, even though at least two sections have d=64 with E zero there. This finishes the exclusion.
