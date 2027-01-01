# A uniform Walsh penalty when u=512 at weight 548

Use the [model at 548](model548.md) with biased t. In the split coordinates e on six bits and y on four use

    L=1+σ₂(e),   A=[y=0],   Q=⌈wt y/2⌉ mod 2,
    δ=[wt e in {1,4,6}],   B=A+LQ+δ,
    R=q+M=Q+α,   M=L+β+v·y,

where α is nonconstant affine on e and β affine. Here F₀+B is quadratic or lower. Let U be the sign of F₀ on M=0,R=1 extended by zero, and X its unnormalized Walsh transform in this note only. We prove

    Δ=64|supp U|−4Σ(|X|−16)₊=Σ min(X²,(|X|−32)²)/16 ≥2560.

The equality is Parseval. The bound allows zero or nonzero v.

## Common correction words at u=512

Write a₀=β+v·y, χ=(−1)^(a₀+α), d=2⌈wt y/2⌉−3 and σ=(−1)^z. The Z comparison for this orientation of Q uses

    Z*=χ(d−2σ(L−2δ)),       V=(Z−Z*)/8,      H=V₀+V₁,
    D=(X₁−X₀−4M)/8,         K=F₀+M+D+LR.

Reduce the quotients modulo two. Substitution at the seven e weights and five y weights gives Z*≡(−1)^q+4J modulo eight. It equals the sign of q on J=0 except at e=111111,y=0,z=1. Its normalized transform has fourteen entries of magnitude one half and no others by the same weight calculation as in the [balanced case](bal548.md). Hence V is quartic or lower and H cubic or lower. The difference in z of X+Z modulo sixteen is

    4M+4χ(L−2δ)+8(D+H) ≡ 4a₀+8(L+δ+Lα+D+H).

By [integer divisibility](linear11.md) this gives both D+H+δ+Lα and K+A+H quadratic or lower. With W counting the ones of V on J=0, the [paired](switch532.md) and [second](pure448.md) budgets read

    32E+Δ+192 max(0,W−1) ≤ 152n+63232−112·548−16 wt M−96·512,
    E+6 wt V ≤ (192n+6912−56(wt M+512))/32 + 16,

where k,p count F₀ on M=R=0 and K on M=1,R=0 respectively, i counts the overlap of the k positions with D and E=7(k+p)+6(wt(D on M=0)−i). The extra sixteen in the second bound allows a single difference of magnitude 24.

## The first three digits

Write the dual variables as ξ on six bits and η on four. We have

    X ≡ 4a+8B₁+16C₁ mod 32,

where a is a constant bit, B₁ quadratic with quadratic part σ₂(η), and C₁ quartic or lower with fourth part η₁η₂η₃η₄.

Indeed let I=(1−M)R. Its integer lift modulo four has degree at most six by XOR expansion. Modulo four the lift of U is I−2IF₀. The degree-eight part in IF₀ over the binary field is the product of σ₂(e)σ₂(y) with the fourth part of B. This equals the six-variable volume times σ₂(y), since σ₂(e)σ₄(e) has the volume as top and the square of σ₂ vanishes in degree four.

Expand characters as products of 1−2xᵢaᵢ, where x is the primal and a the dual vector for this expansion. The coefficient on a subset S of dual coordinates is (−2) to the power |S| times the sum of U multiplied by the corresponding primal monomial. The constant is divisible by four, since |supp U|=(n+512−wt M)/2 is divisible by eight and the sign changes have even count by degree. Linear coefficients are divisible by eight by the degree-eight bound modulo four. Quadratic coefficients modulo sixteen are eight at every y pair and zero elsewhere, by the top part above. Cubic coefficients are divisible by sixteen and those in orders at least four vanish modulo 32 since I has degree four modulo two. This gives the first two digits. Subtracting 8B₁ contributes sixteen times the divided square of σ₂(η) in order four, proving the assertion for C₁.

## The third part in ξ

Fix η. The partial y transform tₑ is even and tₑ/2 modulo two has cubic part α₁σ₂(e), where α₁ denotes the linear part of α.

For v=0, on M=0 labels the y level Q=1+α has size six or ten, so the half size is odd. The sign changes from A have parity α. Those from the remaining quadratic in y have constant parity by multiplying by the level indicator and taking the top coefficient, after replacing LQ by the label constant L(1+α). Multiplication by the label indicator 1+M gives the claimed cubic part.

For v nonzero take s=v·y and three complementary coordinates b. On s=L+β the b polar of Q has rank two. The two levels have even sizes with half sizes of the same parity for either level at fixed s. The sign change from A has parity α(1+L+β). The rest gives parity affine in e and s. Indeed replace LQ as before and multiply the remaining quadratic sign exponent in b by the level indicator of Q. The coefficient of the b volume comes from fixed b polars and b slopes affine in e,s, or from the product of the fixed homogeneous quadratics. Label constants have no effect. This proves the claim.

The degree-three coefficients in ξ of X divided by sixteen modulo two are the complementary coefficients of α₁σ₂(e), by expanding the six-bit characters and summing tₑ/2 against three coordinate bits. The lift of B₁ contributes no cubic here since it is affine in ξ for fixed η. The complementary form has the shape τP, where τ is linear and P has rank four on ker τ. Indeed in a basis starting with α₁, the remaining five variables carry a rank-four polar after restriction to ker α₁. Put it in two paired blocks. Taking complementary indices exchanges the pairs and contributes the unused fifth coordinate as the factor τ. This computation is independent of basis by the volume pairing on exterior powers.

Every cubic with this top weighs at least twelve. On the two levels of τ the quadratic polars differ by rank four. Either one has rank four and weight at least twelve, or both are nonzero and each weighs at least eight.

## Summing the penalties

The distances to 32ℤ can only decrease the squared-distance sum. If a=1 then Δ≥1024+8 wt(B₁+C₁), at least 1024+8·16·12=2560 by the ξ sections. If a=0 then

    Δ≥4 wt B₁ + 16 wt(C₁ on B₁=0).

When B₁ has no ξ slope, it is one for six or ten η, and each other η contributes at least twelve to the second weight. When the ξ slope is independent of τ, each η cuts out a hyperplane on which the cubic remains nonzero, since restricting the rank-four polar on ker τ by one more equation leaves rank at least two. This gives Δ≥2048+16·16·4.

Finally suppose the slope equals τ. On B₁=0 substitute for τ a quadratic in η with nonsingular polar. The remaining ξ polar of C₁ equals this quadratic times P plus an affine family in η. Indeed the fourth part of C₁ uses only η, and its pure ξ cubic is τP. A scalar projection nonzero on P has weight at least six. At each of these η the quadratic on five remaining bits weighs at least eight. Thus Δ≥2048+16·6·8. All cases give the stated bound.
