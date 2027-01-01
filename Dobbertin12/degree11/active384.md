# Small even sections at weight 384

Among the [projected weight rows](cosets.md) with common radical dimension one, the only ones with a≤64 are (a,d,e)=(0,184,184) and (64,160,160). Neither is possible. We show that the value of the even spectrum on six parallel flats forces too much energy on one or two frequencies in their common direction.

Use [the factored notation](cubicfactor.md), with T=zR, R=u₁u₂+u₃u₄ on four bits u. Write v for the remaining six bits in a z section. Let Bᵢ denote the two sections of B=(Y₀−2T)/4 modulo two. Put b′=wt(B₁ on R=0), and let j count positions on T=1 with |Y₀|=2. The two comparisons with the odd sections are both light, so I≥3c in the [coset inequality](cosets.md). Using

    d₀≥169+3(a+b′)/4+j/2,     d₁=3c/4+z₁,     η=2(480−d₀−d₁),

in 56η≥1536−4z₁ gives

    84b′+56j+108z₁ ≤ 112(311−3(a+c)/4)−1536.

Thus b′≤28 and j≤42 for a=0, while b′≤12 and j≤18 for a=64.

Both B sections have degree at most four. Their fourth parts differ by Γ(pol R)=u₁u₂u₃u₄, since the fourth-order coefficients of Y₀ agree modulo eight across the two z sections and 2R=1−(−1)^R. A quadratic on u that vanishes at all ten inactive values R=0 is a multiple of R. Indeed use the origin, unit inputs, mixed weight-two inputs and the all-ones input to recover this assertion.

## Slopes of the six active sections

When a=0, the fourth part of B₁ is u₁u₂u₃u₄. Its degree in v is at most three, with constant cubic coefficients. One inactive layer must vanish, since otherwise the ten inactive layers cost at least 10·8>28. Thus the v-degree is at most two. Each v-quadratic coefficient is affine in u. A nonzero one is nonzero on at least two inactive layers, since the six active values cannot contain an affine hyperplane of size eight. This costs at least 2·16>28, so all such coefficients vanish. A linear coefficient nonzero on any inactive layer would cost at least 32. These coefficients are quadratic or lower in u, so each is a multiple of R. Consequently B₁ is affine in v with a single common slope on the six active layers.

When a=64, the fourth part of B₀ is a decomposable four-form F by the quartic minimum. The word (1+R)B₁ vanishes since it has degree at most six on ten bits and weight below sixteen. Thus a v-monomial of degree at least three has affine or constant coefficient in u vanishing on the ten inactive values, so is absent. Each v-quadratic coefficient is a multiple of R. Its second-degree part is a double contraction of F, hence has rank at most two. Indeed contracting a volume twice gives zero or a decomposable two-form. This rules out R of rank four, so B₁ is affine in v again.

The single contractions of F by the v directions span at most one dimension. If two were independent the corresponding double contraction would be nonzero, as is seen on the four-dimensional space carrying the volume. The cubic parts of the v-linear coefficients of B₁ are precisely these single contractions. Hence every such coefficient is a linear combination of one fixed cubic and R, since any linear combination of degree at most two vanishes on the inactive layers. On the active layers this leaves at most two distinct v slopes.

## A Fourier energy inequality

For each slope λ that occurs define the real word on four variables

    f_λ(u) = Σᵥ (−1)^(λ·v) Y₀(1,u,v) / 64.

Each unnormalized Walsh coefficient is bounded by 512/64=8. Indeed the sign-pair decomposition gives Y₀=hat(t)/4 and hat(Y₀)=512t with t taking values 0,±1. Fixing z averages the two corresponding coefficients with signs. Parseval gives Σᵤ f_λ²≤64.

On an active layer with slope λ(u), Y₀ equals −6(−1)^B₁ except at the j exceptional positions, where it equals 2(−1)^B₁. Therefore

    36−j/8 ≤ Σ_{R(u)=1} |f_{λ(u)}(u)| ≤ √(6·64·number of slopes).

For one slope j≤42 contradicts this bound. For two slopes even j≤18 is impossible.
