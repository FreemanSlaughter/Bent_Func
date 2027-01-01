# Seven two-label exclusions by simultaneous first differences

Number the eight constant-matrix profiles in [the preceding comparison](leaf8.md) in the order of the final list in [the log](tail_checks.txt). This argument excludes rows 2 through 8. It needs no further search over quadratic forms.

Write the three nonzero projections as P₁,P₂,P₃=P₁+P₂ and set Kᵢ=T+Pᵢ. In all seven rows K₁ has rank two and weight 64, while K₂ and K₃ have rank four and weight 96. Indeed a profile ik.u.v has K weight 136+u−v and K rank 2k. Each K therefore depends only on the coordinates of its polar image. We have K₁+K₂+K₃=T. Write Sᵢ for the active group Pᵢ=0 with nonzero label, on which precisely Kᵢ is one. In units with ceiling 3264, the margins and sizes are

| Row | Margin | Size of S₂ | Size of S₃ |
|---|---:|---:|---:|
| 2 | 56 | 48 | 48 |
| 3 | 32 | 52 | 44 |
| 4 | 101.376 | 60 | 36 |
| 5 | 136 | 48 | 48 |
| 6 | 88 | 50 | 50 |
| 7 | 65.376 | 54 | 46 |
| 8 | 42.752 | 54 | 54 |

The margins are the logged integer margins divided by 1000. Group sizes are half the sum of the three active weights less the weight of the corresponding projection. No first-difference penalty has yet been applied in these seven rows.

## Three restrictions on one exterior slice

Take the cheaper combined exterior slice as in [the preceding proof](leaf8.md), so that the paired correction U=T+P₁+P₂. Use the same origin of the two free bits for all three directions. Define Lᵢ by the X difference from this origin to direction i being 4Pᵢ+8Lᵢ modulo sixteen. As there, use Iᵢ=Lᵢ+A+T, with A the constant of F on the slice. Then

    L₁+L₂+L₃ = U+P₁P₂,
    I₁+I₂+I₃ = U+P₁P₂+A+T.

The first equation follows by integer second differences, with the product coming from the carry in adding P₁,P₂. The second follows by adding three copies of A+T.

For each fixed i, any one of Iᵢ on Kᵢ=0 costs at least 12 in doubled slice pricing by the preceding parity test. The cost is at least 24 except possibly on an inactive nonzero label. Indeed, on an active point of Kᵢ=0 the label is nonzero and the paired coefficient of π is zero. A nonzero first difference of an affine word on the pair forces two ones. On an inactive zero label either A=1, costing 28, or the pair word X/8 modulo two is affine since U=0 there, again forcing two ones. We apply this bound separately for each i without adding the three bounds.

## A cubic of small weight on a quadratic level

Write Γ for exterior divided square. Since Lᵢ has fourth part Γ(Pᵢ) by [integer lifting](gram8.md), the fourth part of Iᵢ+TKᵢ is Γ(Kᵢ). For i=1 this is zero. For i=2,3 it is the volume on four coordinates y carrying Kᵢ. Choose any one of the six y with Kᵢ=1 and write Dᵢ for the indicator of that y, extended over the complementary coordinates. Put D₁=0. Then

    Cᵢ = Iᵢ + TKᵢ + Dᵢ

has degree at most three and agrees with Iᵢ on Kᵢ=0. Its weight on that set is at most eleven by the margins.

For i=1, consider the three parallel six-flats with K₁=0. A nonzero cubic part on their common direction gives at least eight ones on each, and otherwise each nonzero restriction has at least sixteen. Thus C₁ vanishes there.

For either rank-four Kᵢ use four complementary coordinates z. On the ten rows Kᵢ(y)=0 the z-cubic part is fixed, so if nonzero it costs at least twenty points. Each z-quadratic coefficient is affine in y, and if nonzero it is one on at least four of the ten rows, by the four-bit quadratic spectrum. That would cost at least sixteen points. A nonzero z-independent row also costs sixteen. Hence the sole possible nonzero restriction of weight at most eleven consists of eight points on a single row, in a z hyperplane.

Only rows 4 and 5 have margin at least 96. There P₁=K₂+K₃ has rank eight, so the polar images of K₂,K₃ are complementary and the other rank-four form can be taken on z. On Kᵢ=0 an inactive nonzero label requires both other K bits to be one. The six ones of the other rank-four form meet a z hyperplane in at most four points. Therefore eight errors would cost at least 4·12+4·24=144, too much. This proves Cᵢ vanishes on Kᵢ=0 for each i.

## Recovering the active signs

Every cubic or lower supported on Kᵢ=1 equals Kᵢ times an affine function. For rank two this is divisibility by the indicator of a codimension-two flat. For rank four, expand in z. A coefficient of z-degree at least two would be affine in y and supported on six points, hence zero. Each linear z coefficient is quadratic or lower and supported there, so is zero or Kᵢ. To see the latter, a nonzero quadratic or lower supported on the six-set has weight at least four, and its sum with Kᵢ would have weight at most two. Finally the z-constant part is supported on the six-set and has even weight by degree. The affine functions restricted to this set realize all even words, since the set has xor zero by degree and spans the four-space by the quadratic spectrum. Thus for some affine functions ℓᵢ,

    Iᵢ=Kᵢ(T+ℓᵢ)+Dᵢ.

Summing gives A=U+P₁P₂+ΣKᵢℓᵢ+ΣDᵢ since TΣKᵢ=T. On Sᵢ this reduces to A=ℓᵢ+Dᵢ. The sign of A applies to both exterior settings as F has zero exterior label in the chosen coordinates.

For either i=2 or 3, consider the normalized Fourier absolute sum of the indicator of Sᵢ signed by A. It is unchanged by the affine term. This signed indicator is the product of three factors, the signed six-set of Kᵢ with one minus sign, the ten-set of the other rank-four form, and the complement of K₁. Their absolute sums are at most 6/4, 10/4 and 3/2 respectively. Indeed the signed six-set has all four-bit transform entries divisible by four by sign parity and zero xor, so use |m|≤m²/4 and Parseval. The unsigned ten-set has constant coefficient 10 and fifteen further magnitudes 2 by the rank-four quadratic spectrum, giving mean 40/16. The last factor has the transform of a three-set on two bits. These sums are unchanged by extension along unused coordinates. The convolution inequality gives a bound of 45/8 for the product, even if the factors depend on overlapping coordinates.

Choose the larger of S₂ and S₃, of size s between 48 and 60. Its [frequency charge](plane1088.md) is now at least 18s−720. The earlier charge was at most max(0,18s−864), since the earlier chord estimate takes at least (s+60)/16≥27/4 using the interval from six to ten. This gain of at least 144 exceeds every margin in the table. The seven profiles are impossible.
