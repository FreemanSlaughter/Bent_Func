# Switching at 532, a seven-flat H with d positive

Use the [switching notation](switch532.md). Here wt H=128, so H is an affine seven-flat. This argument rules out its projections onto one or two e values, and onto all four when v is outside the three-space of normals to its y sections. The [checker](check_anchor.cpp) includes check_cells532.cpp and uses C++17 with assertions enabled.

Write subscripts e for the contributions of individual sections, and put

    rₑ = cₑ−jₑ,     aₑ = 7rₑ+iₑ,     r = Σrₑ.

Thus rₑ counts ones of K on R=0 outside the support of D on M=0. The charge inequality is

    32Σaₑ + 192d + 192(W−1) + Δ ≤ B(n,t).

The allowances B are 24768,21696,18624 for n=496 and 29632,26560,23488 for n=528, in increasing order of t. The square bounds of the [switching argument](switch.md), charging the additional X cost 224r+32i+192d, give

    192 wt V + 224r + 32i + 192d ≤ 136n − 112(512+t−n)/2 − 256 + 512 + 7168 ≤ 53248.

In the branches below d≥64 directly. Hence wt V is 128 or 192 by the low weights of RM(4,11), and is 128 whenever d≥96 or r≥20. In the minimum case V is the graph of an affine z on H.

## Section estimates

The word Kₑ restricted to R=0, extended by zero, has sixth part the third divided power of the polar of Q. Indeed Kₑ has fourth part the second divided power, and the product coefficient is three. Its support has even size and vector sum zero by degree. Its affine Gram matrix over the binary field has the constant row zero and nonsingular linear block, from the sixth part in symplectic coordinates. Thus the support spans affinely and cₑ≥10 (the nine affine evaluation rows are independent and have a common nonzero orthogonal vector). Outside any affine f-flat at least 9−f points remain for f<8. To see this, project from the flat modulo its direction. The vectors span dimension 8−f and have sum zero. In particular rₑ≥2 always, from M=0.

The checker supplies the following other estimates. A meets any hyperplane in at most 30 points and any six-flat in at most 22. Its distance to a quadratic is at least 46. For A plus a quadratic of polar g on a level of Q the minimum weights are bounded below as follows.

| g | Q=0 | Q=1 |
|---|---:|---:|
| 0 or pol Q | 10 | 36 |
| other | 24 | 20 |

In the first entry the weight is at least 58 unless the correction vanishes on Q=0. Use the 436 polar orbits of [the cell calculation](cells532.md) and all 512 affine corrections. For the whole-space distance use the linear ten-position action preserving A. For the level counts, use the affine action preserving Q. A swap among the first nine positions preserves both words linearly. For a swap of the last position with i, add the translation with all bits set except i (all bits set for the ninth position). The checker verifies that this preserves Q and changes A by Q times an affine function, which is affine on either level.

We will use Δ≥3520 whenever n=528, t=480 and F₀ equals A plus an affine correction on each section of Q=1, M=0. In fact α=0. The ten-position action on nonzero characters has representatives v=1 and 7, corresponding to even subsets of sizes two and four modulo complements. The number of e values where M=0 requires v·y=1 is respectively three and one by n=528. For each of the two levels of v·y transform the sign of A supported on Q=1 using the 128 frequencies modulo v. Each affine correction permutes that section's frequencies by a shift and may change the overall sign. At a fixed frequency the two lifts and four e characters give all eight patterns of section signs modulo a common sign, since the four right sides of the v·y equations have odd sum. Thus section signs are immaterial. We fix the first shift at zero by common translation and order the last two shifts on equal levels. The checker sums

    Δ = Σ min(|hat U|²,(|hat U|−32)²)/16

by Parseval, over all remaining shifts. The minima are 4608 and 3520.

## Projection onto one e value

H is a hyperplane in one section. All Dₑ restricted to M=0 have a common quadratic polar on ker v since D+H is quadratic. A nonzero polar would give d≥128. A zero polar gives d≥64 as d>0.

We have W≥30. Off S={e=11}, a section of H already costs at least 128−30. On S, when wt V=128 use the affine graph bound of [the switching argument](switch.md). When wt V=192 the overlap V₀=V₁=1 outside H has size 32. Each such point on S costs one. If any are outside S the three sections there of V₀ cannot have a common nonzero fourth part in y, since this costs at least 3·16 points. So they are at most cubic, and any nonzero one has weight at least 32. It is the whole overlap and has at most half its weight inside A, because it is a five-flat, and the checker below gives at most 16 points of A on every five-flat. Thus the overlap costs at least 32 in all cases.

Consequently d<128, and exactly one section has D on M=0 supported on an affine six-flat of size 64. The other three sections have Σcₑ≤52 by the charge inequality. Their corrections Kₑ+A have a common polar g. The table forces g=0 or pol Q, α=0, and all three corrections zero on Q=0. In particular their linear parts agree (Q=0 affinely spans). The four linear parts sum to a nonzero vector, the slope of H, since K+A+H is quadratic. Thus the exceptional section has cₑ≥58 and jₑ≤40, the latter since Q has rank at least four on a six-flat. Hence r≥48. This forces n=528,t=480 with at most 1024 left. On M=0,Q=1 each section of F₀=K+D+M+LR agrees with A plus an affine function, since g=0 or pol Q and the D restrictions are affine. The bound on Δ rules this out.

## Projection onto two e values

H has two parallel six-flat sections with common rank-two polar λ. The polars of the four D restrictions to M=0 take two values twice each, differing by λ restricted to ker v. Hence d≥64, since a nonzero polar costs at least 32 in each of two sections and an affine nonzero section costs at least 64.

At least one section off S costs 64−22=42 toward W. If the other is on S, V₀ restricted to H is cubic or lower. Otherwise the fourth part on the direction of H gives at least 7·8 points of V₀ outside H, whereas only 32 are available. On the S section of H, V₀ differs from A+Q in at least four positions, since Q has rank at least four on the six-flat and the fourth part of A there is nonzero. Thus W≥46 in either case.

This gives d<110. Both polars cannot be nonzero. If both are zero, d=64 in a single affine section. The other three sections have Kₑ+A polars taking two values differing by λ. At most one of the two values can be zero or pol Q. Thus r≥10+10+20=40, exceeding the available 8704/224.

If one polar is nonzero, it has rank two. The two nonzero restrictions have weights from 32,64,96, and the other two restrictions vanish. Hence d is 64 or 96. The latter fails by r≥20 from the two vanishing sections. In the former both supports are five-flats, so r≥20+2·4=28. The allowance forces n=528,t=480. On the two vanishing sections the common polar of Kₑ+A must be zero or pol Q by the table, since 2·24 exceeds 8704/224. The polar of Kₑ+A+Dₑ restricted to ker v is independent of e. It follows that F₀ has the required affine corrections on Q=1,M=0. At most 2432 is left for Δ, a contradiction.

## Projection onto all four e values, v transverse

Write Λ for the three-space of y normals of H, and hₜ for the eight parallel five-flat indicators with labels t in three bits. Assume v outside Λ. Thus Hₑ=hₜ for a label depending affinely on e. Write o for the minimum number of points outside A in any of the eight flats. It is invariant under the ten-position action, since its linear part preserves A and translations permute the sections of a given direction. The checker gives o≥16. Thus W≥3o from the sections off S. For wt V=128 and o=16 the S contribution is at least two, by checking all affine z against A+Q on all eight flats before the symmetry reduction.

On M=0 each Dₑ has third part the product of the three independent forms in Λ restricted to ker v. Its weight is 16 or at least 32. Indeed use the three forms as coordinates, leaving four others free. A nonzero quadratic polar on the four free coordinates costs at least four points on each of eight fibers. A nonzero affine family of slopes on the free coordinates with zero polar costs eight points on at least four fibers. Otherwise the weight is a multiple of 16 and the cubic part prevents zero. At weight 16 the support is one fiber.

So d≥64. If d≥96 then wt V=128, W≥50 and r≥8 force equality d=96,r=8. But a section of weight 16 is then necessary, and its four-flat gives rₑ≥5, impossible. With d<96 some section has weight 16. In that section Dₑ=hᵤ on M=0 for some label u. The quadratic part of Dₑ+Hₑ on ker v is common across sections. The quadratic part of hₜ+hᵤ depends only on τ=t+u. It follows on every section that Dₑ on M=0 is h_{t+τ} plus an affine word. A nonzero affine change would cost at least 48 on that section, giving d≥96. Hence all four are minimum, d=64,r≥20, and wt V=128.

Choose a section with least aₑ. Write w=3o+2 if o=16, and w=3o otherwise. Necessarily

    aₑ ≤ floor((29632−192·64−192(w−1))/128) = C ≤ 62.

Write K=A+H+P with P quadratic. The weight of A+Pₑ on R=0 is at most floor(C/7)+16+24≤49, because jₑ≤16 and the checker gives at most 24 points of either Q level in a five-flat. Normalize the polar of Pₑ by the ten-position action as above. The checker retains 6000 possibilities for A+Pₑ on the two levels together. For each of the 97155 three-spaces of normals, enumerated by the increasing greedy basis, it tests labels t,u and all transverse hyperplanes M=0. The preliminary cutoffs use that jₑ is bounded by 16 and by the weight of Kₑ on the u fiber of R=0. The checker minimizes aₑ over those hyperplanes. There are 5548 retained combinations of normal space, level, corrected word and labels.

Every retained minimum is on Q=0, with polar of Pₑ equal to that of hₜ+hᵤ or differing by pol Q. Its cost is at least 36 for o=16 and at least 42 for o=20, with no other o possible. Charging the minimum four times excludes n=496. If t=512 in the notation for wt R, two sections lie on Q=1 and must cost at least C+1 each, exceeding the allowance. The case wt R=544 is immediate. Thus n=528 and wt R=480. By the common offset τ the polar conclusion holds on all four sections. This gives the required affine corrections to A on M=0,Q=1. At most 3328 is left for Δ, again impossible.
