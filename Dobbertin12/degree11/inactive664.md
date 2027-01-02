# A sharp inactive weight bound for the weight-664 model

Use the [degree-nine phase notation](phase576.md). On triples x,y, a four-bit vector z and a bit u put

    f=[x=0],    g=[y=0],    Q=z₁z₂+z₃z₄,    Z=z₁z₂z₃z₄,
    T=f+g+uQ,   B=(Y₀−2T)/4 mod 2,          b=wt(B on T=0).

**Claim.** Every such B has b≥24, independently of the odd phase. The bound is sharp if one imposes only the polynomial condition below. We first give a short proof of b≥6 which suffices whenever a phase comparison requires b<6.

## Polynomial condition and the short bound

As in the [two-triples calculation](planes448.md), the integer lift Y₀ modulo eight has degree at most four. Expand twice the binary sum of f,g,uz₁z₂,uz₃z₄ over the integers modulo eight. Only singletons and pairs contribute. Subtracting the singleton terms from Y₀ and dividing by four gives a quartic or lower word. Consequently over the binary field

    B=fg+u[(f+g)Q+Z]+K(x,y,z)+uR(x,y,z),    deg K≤4,    deg R≤3.       (1)

For fixed (u,z) the parity of B over the 64 choices of (x,y) is one from fg. Its parity on f≠g is A(z)+κu with A affine and κ constant. Indeed summing over f≠g adds the sums on x=0 and y=0. Only the two pure triple coefficients contribute to this sum, and the contributions from fg cancel. Thus the parity on the inactive part of each slice is

    1+A(z)+u(κ+Q(z)).

If A is constant this word has weight at least six. Otherwise its two restrictions have weights eight and at least six by nonsingularity of Q. This proves b≥6.

## Two product bounds

Let P be the seven nonzero vectors in a triple and let Z₀,Z₁ be the levels Q=0,1 of sizes ten and six. Both have even size and vector sum zero, as seen from the degree of their indicators. Every nonconstant affine function has at least four ones on Z₀ by the quadratic weight formula. We use these lower bounds on the minimum positive weights of restricted polynomials.

| Domain | Degree ≤0 | ≤1 | ≤2 | ≤3 |
|---|---:|---:|---:|---:|
| P | 7 | 3 | 1 | 1 |
| Three bits | 8 | 4 | 2 | 1 |
| Z₀ | 10 | 4 | 1 | 1 |

On a product of domains a total-degree bound d gives at least the smallest product of the corresponding entries over all allocations of d among the blocks, whenever the restriction is nonzero. To see this, choose on the first domain a basis of restricted monomials adapted to the degree filtration. In the expansion with coefficient functions on the remaining domains, a monomial of degree i has coefficient of degree at most d−i, since reduction to the basis does not raise degree. Take a nonzero coefficient of largest such i. Everywhere that coefficient is nonzero, the first-domain word is nonzero and has degree at most i. Induction proves the assertion.

In particular the degree-three minima are at least 24 on P×P×(three bits) and at least 21 on P×P×Z₀.

## Forcing the form of the corrections

Suppose b<24. On u=0 and x,y in P the inactive error equals K. If K varied in z there, some derivative in a z direction would be nonzero. On the quotient by that direction it would have degree at most three and weight at least 24 by the first product bound. Each differing pair would already cost one error. Thus on P×P the word K is independent of z and is either zero or supported at one pair (x,y), costing 16 in the latter case.

On u=1 and x,y in P the inactive domain has z in Z₀, with error K+R+Z. The restriction of Z to Z₀ has a cubic extension to all z, for example Z+[z=1100], since the added point is in Z₁ and cancels the top coefficient. Hence R+Z is either zero there or has weight at least 21. In the case of a single exceptional (x,y) for K the errors already cost at least 16+10 if R+Z vanishes and 16+21−10 otherwise. So K vanishes on P×P for all z.

We have

    K=f a(y,z)+g d(x,z)

for affine a,d. Indeed use the basis of the seven monomials of degree at most two together with the zero indicator on each triple. It respects the degree filtration and the first seven functions are independent on P, since the only nonzero word supported at zero has degree three. Vanishing on P×P forces every term to contain f or g and degree excludes their product.

If R+Z is nonzero on P×P×Z₀, there are at least 21 errors there. On u=1, z in Z₁, the inactive points are the two punctured axes x=0,y in P and y=0,x in P. Summing B over Z₁ on either axis gives

    L(x,y)=Σ_{z in Z₁}(R+Z),

since K is affine in z there. This L is affine in x,y because terms of R of degree at least two in x,y have affine coefficients in z. A nonzero affine word on the two punctured axes costs at least four ones there. Indeed a nonzero homogeneous slope costs four on the corresponding axis when the constant is zero, and constant one gives at least three on each axis. Thus L vanishes identically. But the parity of R+Z over all z is one for every x,y. This forces at least 49 errors on P×P×Z₀, again impossible. We conclude that R=Z on P×P×Z₀.

It follows that

    R=h(z)+α f+β g+Qℓ(x,y),    h=Z on Z₀,

where α,β are constants, h has degree at most three and ℓ is linear. For each z in Z₀ apply the same triple basis argument to R+Z. The two pure triple coefficients are constant by degree. After removing αf+βg, every term of degree at least two in x,y has an affine coefficient vanishing on Z₀, hence zero. Linear terms have quadratic or lower coefficients vanishing on Z₀. The only such coefficients are zero and Q, as evaluation at zero, the four units, the four nonpaired two-bit sums and 1111 shows.

## The remaining errors

Write E(z)=1+a(0,z)+d(0,z) and τ=α+β. On x=y=0 the inactive weight is

    wt E + wt(E+τ on Z₀).

This is at least ten unless E=0 and τ=0. Indeed a nonconstant E contributes at least 8+4.

On Z₁ at u=1, each punctured axis carries an affine word in its triple with slope independent of z. The two extrapolated values at the origin are

    1+h+Z+a(0,z)+α,       1+h+Z+d(0,z)+β.

Each has odd parity over Z₁ because h+Z vanishes on Z₀ and has odd total parity. An axis with zero slope therefore contributes at least seven errors, and one with nonzero slope contributes at least 3·6=18. Thus the two axes cost at least fourteen, finishing the proof except when E=0 and τ=0. In that case their extrapolated values differ for every z in Z₁. If both slopes are zero the cost is 7·6=42. Otherwise it is at least 18+7. This proves the claim.

For sharpness in (1), take K=f and R=g+Z+[z=1100]. The only inactive errors occur on u=1, at x=y=0 with z in Z₀, and on both punctured axes with z=1100. Their number is 10+14=24. This example concerns (1) alone and does not assert existence of compatible Walsh data.
