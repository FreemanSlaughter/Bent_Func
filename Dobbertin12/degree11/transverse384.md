# The last 234 profiles at cubic residue weight 384

**Proposition.** In the twelve-variable problem with nonlinearity at least 2012, the degree-nine cubic phase cannot have even residue weight 384.

We complete the [four-point comparison](cosets.md). The [common radical argument](common384.md) treats 30 rows, and the [active-layer argument](active384.md) treats the two remaining rows with small even section. Here we exclude the other 234. The [checker](check_transverse384.py) enumerates small exterior-algebra tables and choices on four bits.

## Setup and budget

On each ten-dimensional section write the coordinates as (u,w), of dimensions four and six. Take T=zR with R=u₁u₂+u₃u₄ by the [low-weight classification](cubicfactor.md). Let β be the polar of R on four bits, also denoting its pullback by β. Let W be the w space. The two quadratic phase polars U,V have rank eight, with U+V=β and common radical spanned by one vector h in W. The odd sections are ordered by weight. Keep the section words A=B₀, B₁, C₀, C₁ from the earlier arguments. With Γ denoting exterior divided square, their fourth parts are respectively

    D,    D+Γ(β),    D+Γ(U),    D+Γ(V).

Indeed the order-four coefficients of the four Y slices agree modulo eight. The integer lifts of 2R and the two quadratic signs contribute the indicated divided squares. Here Γ(β) is the four-variable volume in u.

Write a=wt A, d=wt C₀, e=wt C₁, c=d+e, and b=wt(B₁ on R=0). Let Z be the old lower bound for z₁, the count of odd entries equal to their reference signs. Use the lower bound I₀ for I from the four-point comparison. Since η≤2(311−3(a+b+c)/4−z₁), its inequality (2) gives

    84b + 108(z₁−Z) ≤ S,
    S = 112(311−Z) − 84(a+c) − 1536 + 3c + 4Z − I₀.

The checker takes the original rows with a>64 and verifies the following facts.

* The floor of S/84 is below 16 for 170 rows, between 16 and 31 for 58, and between 32 and 36 for six. All have d<160.
* When S≥84·16 we have d<128 or e<152.
* In the last six rows either d=0 or 64, or d=e=120 with a<136, Z=0 and S−108·8<84·32.

The cases below use the actual weight b, which may be smaller than its bound.

## Two facts about eight variables

For an eight-variable quartic with fourth part F, denote the ranks of exterior multiplication by F in degrees 0,1,2 by r₀,r₁,r₂. Its weight is at least 2r₀+2r₁+r₂ by the [evaluation Gram bound](r10pairs.md). This applies on every translate of a given eight-space. On six variables the analogous bound is 2r₀+r₁.

Let J be nonsingular on an eight-space, and let α be a rank-two form, a product of two independent covectors. Call their span isotropic if they pair to zero under the inverse of J. For F=Γ(J)+αP with P any two-form, we use the following lower bounds.

| Span | Weight bound | Exceptional condition |
|---|---:|---|
| Isotropic | 40 | None |
| Nonisotropic | 38 | May drop to 32 only if P and J agree on the radical of α |

To check, use J=12+34+56+78 in paired notation. A symplectic basis change makes α either 13 or 12. Only the restriction of P to the six remaining coordinates matters. The checker tries the 32768 possible forms for each choice. In the second row the sole exception is P=34+56+78 on those coordinates. We also use the six-dimensional bound 6 for Γ of a nonsingular form plus a decomposable four-form, obtained by taking the extra four covectors in paired coordinates. Their span has inverse polar rank two or four, so a coordinate four-set suffices. With no extra term the bound is eight.

## Geometry of the restrictions

Fix any complement W′ to h in W. On W′ the forms U,V coincide. The common restriction has radical dimension t, which is one or three. In fact this dimension is odd, and its radical pairs injectively into the dual of the four u coordinates. A kernel vector would be a second common radical vector. The coupling is the same for U and V.

To see the resulting normal form, split off a nonsingular summand of W′, changing the u lifts to be orthogonal to it. The t remaining w coordinates pair with t independent forms in u. Write K for their common kernel on u. After splitting these t pairs the residual forms are the restrictions on K, since on K the coupling vanishes. More explicitly, vectors in K can be made orthogonal to the t selected u partners by adding radical vectors of W′. This leaves their mutual pairings unchanged.

The second radical directions of U,V project to nonzero vectors k,l on u. If t=3, K is a line and k=l. If t=1, write the coupling as β(y,·) for y nonzero. On K=y-perp the two residual forms have rank two, and their sum is β restricted to K, also of rank two. On a three-space over the binary field a rank-two alternating form is determined by its radical line. Consequently k,l,y are pairwise distinct and β(y,k)=β(y,l)=0.

For U choose v with β(v,k)=1 and put H=v-perp on u. Any eight-space projecting onto H with kernel W′ is nonsingular for U. Indeed it avoids the radical and complements it. The analogous assertion for V uses β(v,l)=1. On this eight-space the restriction α of β has rank two. For t=3 its covector pair is isotropic, since the three u forms on H are paired to the three radical coordinates of W′. For t=1 it is isotropic exactly when β(y,v)=0. After splitting the coupling pair the inverse pairing on the u covectors is induced from the two-space H∩K. Thus the test is whether β vanishes on H∩K. This holds exactly when v belongs to K, since the radical of β on H is the line through v.

## Fewer than 32 inactive points

Assume b<32. The degree of B₁ in w is at most two. A fourth-degree w term would cost at least four points on each of the ten inactive u layers. After its exclusion, any cubic w coefficient is affine in u, and a nonzero one hits at least four inactive layers since R is bent on four bits. Each hit costs at least eight points. A nonzero quadratic restriction now costs at least sixteen, so only one inactive value p can have nonzero quadratic coefficients.

If p exists let P₁ be that nonzero polar on W. Choose a two-plane through p with its other three points active, and let Sₚ be its quadratic indicator, of polar βₚ. The checker finds such a plane for each of the ten p. Subtracting Sₚ times the coefficients of P₁ from the quadratic w coefficients leaves quadratics on u vanishing off R. Each is zero or R by the [active-layer observation](active384.md). Therefore the part of D with two w coordinates is

    β P₀ + βₚ P₁

for a fixed two-form P₀ on W. The second term is omitted if p does not exist. All other terms of D contain at least three u coordinates.

With p present, require R(p+v)=1 in addition to the previous condition on v. On H the form βₚ restricts to zero or α. To see this, the translated quadratic R(p+·) is anisotropic on the direction of our chosen plane, and also on its orthogonal complement since the original quadratic is hyperbolic. Its six ones are the three nonzero points of each plane. If v is in the plane direction, H contains the perpendicular plane, and the restricted polar βₚ equals α. If v is in the perpendicular plane then H contains the plane direction and the restricted βₚ is zero. Denote the resulting multiplier by f(v) in {0,1}.

On the selected eight-space D is therefore divisible by α. Indeed the three-u terms are multiples of the volume of H, itself divisible by α. Thus D=αP there with P restricted to W′ equal to the restriction of P₀+f(v)P₁. This holds for every choice of W′.

The following four-bit tests finish this case.

* Without p, both U and V admit isotropic choices. For t=3 every choice is isotropic. For t=1 the independent covectors β(k,·),β(y,·) permit β(k,v)=1 and β(y,v)=0, and similarly for l. The Gram bounds on four parallel eight-flats give d,e≥160, impossible.
* With p, the checker finds choices for both U and V in all cases. For t=3 it checks all k,p. For t=1 it enumerates all ordered distinct k,l,y with k,l perpendicular to y and all p. If neither side admits an isotropic choice then the available multipliers across the two sides include both zero and one. The multiplier is computed by testing whether the chosen plane direction lies in H.
* Consequently d,e≥128. Here b≥16, so e<152 by the budget. No isotropic choice is possible on either side. Every choice must be exceptional in the Gram table, since four times 38 is 152. As both multipliers occur, P₀ and P₀+P₁ must both agree on W′ with the common restriction of U,V. Thus P₁ vanishes on every complement of h in W. Any pair independent modulo h lies in such a complement. Comparing the values on (x,y) and (x+h,y) for these pairs shows that P₁ also kills h, a contradiction.

## At least 32 inactive points

Here b≤36. Suppose first d is zero or 64. Then the fourth part of C₀ is zero or decomposable by the minimum-weight theorem. Of the fifteen isotropic two-plane directions of β, each has a unique coset on which R vanishes. The ten inactive points each occur six times. The checker verifies these incidences.

On the preimages of twelve of the directions, U has rank six. For t=3 use the twelve planes avoiding k, so that two coupling forms remain independent in addition to the rank-two part on W. For t=1 use the twelve planes outside K, meaning those not contained in K. They retain one coupling pair in addition to the rank-four part on W. On each inactive preimage, B₁ has fourth part Γ of this rank-six form plus a zero or decomposable term, since the four-u volume vanishes. Restrict further to four parallel nonsingular six-spaces to get weight at least 4·6=24. Hence 6b≥12·24, contradicting b≤36.

It remains that d=e=120 and a<136. If C₀ has a common affine factor, its complementary hyperplane has at least eight occurrences of Y₁=r by the [zero count](cubicfactor.md). This contradicts S−108·8<84·32, since Z=0. By Kasami–Tokura, C₀ therefore has fourth part the sum of two decomposable four-forms. On any nonsingular eight-space for U, multiplication by each of those terms in degree two has rank at most six. Multiplication by Γ(U) has rank 28, so the restriction of D has multiplication rank at least 16 in degree two.

This restriction of D has no linear factor. Otherwise on the corresponding hyperplane Γ(U) would be a sum of two decomposable terms. Restrict to a nonsingular six-space there. In six dimensions the complementary two-form of Γ of a nonsingular alternating form has rank six in paired coordinates. The two other terms have complementary ranks at most two each. This is impossible. Consequently the linear multiplication rank is eight, and each of the four translates has A weight at least 2+16+16=34. This gives a≥136, the final contradiction.
