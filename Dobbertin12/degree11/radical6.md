# The rank-six parity of weight 896 has no cubic on its radical

Use X,Z,F,J,r as in weight768.md. Suppose T has rank six and weight 896. In adapted coordinates (x,w) on eleven bits, T is the sum of three paired products on six x bits and is independent of the five radical coordinates w. We prove that the restrictions of F and J to any fixed x have degree at most two.

Write p=Pr[J=1], a=Pr[T=0,F=1], τ=7/16 and ρ=E[rZ]≤4. All expectations are uniform unless restricted. Parseval gives

    E[256+68T−X²]+E[256−(Z−r)²]=68τ+2ρ−1≤36.75.

Both integrands are nonnegative. The indicated events for a,p cost at least 112 apiece, even if they overlap, and the origin costs 256 extra since X(0)=0 and F(0)=T(0)=0. Thus

    64(p+a) < 21.                                                     (1)

Both F and J have degree four with the same top C, the sum of products of two distinct pairs among the three paired products. Indeed X,Z have all coefficients of order at least four divisible by eight, while the sign r=1−2T contributes exactly this divided square after division by four. Also F+J=U has degree at most two.

## A three-variable calculation

Assume a cubic term in three radical coordinates v. Write the other variables as y=(x,z) with two z bits. In J absorb all coefficients of pairs of v bits by shifting the complementary v bit by an affine function of y. Thus

    J = v₁v₂v₃ + L(y)·v + B(y).

Do the same for F, giving M and A in place of L and B. These two shifts differ by a constant, since F+J is quadratic. Hence the components of L,M have degree at most two and differ by affine functions. Both B,A retain quartic part C. These changes are for computing weights, and do not affect T. Put

    b=Pr[B=1],    l=Pr[L≠0],    b_out=Pr[B=1,L=0],
    a'=Pr[T=0,A=1],            m=Pr[T=0,M≠0].

All probabilities in this display are on y. If L=0 the conditional weight fraction is 1/8 or 7/8 according to B. Otherwise it is between 3/8 and 5/8. Therefore

    p ≥ 1/8 + l/4 + 3 b_out/4,
    a ≥ (9/16)/8 + m/4.                                      (2)

We use b≥8/64 and a'≥1/64. For the first bound, on each z slice the Gram matrix of the six coordinate evaluations on the support of B exchanges the three pairs by complementary quartic coefficients. It has rank six. The support has even size and vector sum zero by degree, giving size at least eight. For the second bound, (1+T)A has full degree six in x on every slice since three pairs contribute to its leading coefficient.

Two useful facts follow for a six-bit support as above. It affinely spans the six-space, since a containing hyperplane would give a relation between the constant evaluation vector and the six coordinates, contradicting the Gram calculation. It has at least three points outside any affine four-flat. Indeed the images relative to that flat must span the two-dimensional quotient and have sum zero. It also has at least two points outside any hyperplane, by the same argument.

## Eliminating L

If a component of L has rank 2i with i=1 or 2, the corresponding component of M has that rank. Its sum with T has rank at least 6−2i, so

    m ≥ (9/16)/2 − (2^(−i)+2^(i−3))/4 = 6/64.

Suppose two components of L are independent. By (2) we have 64l<34. Some component has rank two or four, since otherwise two nonzero independent components would each weigh at least 28/64 and their sum at least 16/64, giving a union of size at least 36/64. Thus 64m≥6, forcing 64l<28 by (2). Any two independent components and their sum must all weigh 16/64, since the next weight is 24/64 and half the sum gives the union. Three independent components would give 64l≥7·16/4=28 by counting all seven combinations. Thus L is supported on two affine six-flats meeting in a five-flat, contained in a hyperplane. So 64l=24 and 64b_out≥2 by the support facts (or the bound 8 on each missing section if the hyperplane involves z only). Hence 64(p+a)≥8+6+1.5+4.5+1.5>21.

If the components span just one dimension write L=cλ. Put B*=B+(1+c₁+c₂+c₃)λ in the binary field. When λ=1 the conditional weight is 3/8+B*/4 because the cubic sign has Walsh coefficient −2(−1)^(c₁+c₂+c₃) at c. When λ=0 it is 1/8+3B*/4. Since B* retains top C we get 64p≥8+64l/4+2+64b_out/2. This excludes 64l≥28 even if m=0, and excludes 64l=24 because 64m≥6. Only 64l=16 is left. Here L is supported on an affine six-flat, so 64b_out≥3. In fact if its projection to z is full, every x section is an affine four-flat. Otherwise at least half the sections are empty. This gives 64(p+a)≥8+4+2+1.5+4.5+1.5>21.

Thus L=0. Now 64p=8+48b and M is affine. A nonzero component of M is active on at least 16/64 of the y points with T=0, measured on the full space, by the Walsh spectrum of T. This costs too much in (2), so M=0. Thus 64a=4.5+48a' and (1) forces 64b<11.

## Removing the two extra coordinates

B is independent of z. Otherwise consider a difference in one z direction. For each fixed remaining z bit this compares two six-variable sections B₁ and B₂ differing by a quadratic R, whose quadratic part does not depend on the remaining bit. If R has rank two, each pair has combined weight at least 22. Indeed either the distance is at least 32, or the difference has support an affine four-flat, outside which the two sections agree on at least three ones. Higher ranks give distance at least 24. If R is affine and nonzero on just one of the two comparisons, that comparison gives at least 32 and the other at least 16. All cases contradict 64b<11.

A differs from B by a polynomial of degree at most two. This follows by comparing after the two shifts, since L=M=0 and the shifts differ by a constant. If a z variable occurs in A, its derivative in that direction is a nonzero affine form, nonzero on at least 16/64 of all points with T=0. Thus 64a'≥8 and 64(p+a)≥14+4.5+6>21. Hence A is independent of z too.

Finally, φ=T(−1)^F now has normalized Fourier absolute sum at most (5/2)√28. Indeed undoing an affine change preserves this sum, the v cubic sign has absolute sum 5/2, and the x factor is supported on 28 points. The nonnegative shifted defects from weight768.md give

    112(a+p) ≤ 4 E[φX]+2ρ−4τ−1 ≤ 5√28 + 21/4 < 32.

But 64(p+a)≥14+4.5+0.75=19.25, giving at least 33.6875 on the left. This contradiction removes the cubic part on the radical.

# At most one varying quadratic coefficient on the radical

Continue in the same rank-six case. Now, for each x, the two w sections of J and F are quadratic or lower. Denote their alternating matrices by B_J(x), B_F(x). Each is an affine function of x, with the same linear part since J+F is quadratic. We prove this linear part has image dimension d≤1.

Measure all weights in this proof in units of 1/64 of the full space. Write s=64(p+a)<21. A nonzero w matrix costs at least 1/4 at its x, for J everywhere and for F on T=0. The two zero sets of matrices each have at most 2^(6−d) points, so d≥3 would give s≥(64+36−16)/4=21. Assume d=2. Both matrices must attain zero. Otherwise even allowing 16 zero positions of the other matrix gives s≥21.

Choose two index forms on x parametrizing the common linear part, giving four classes of size 16. The sizes of T=0 in these classes are either 12,8,8,8 or 10,10,10,6 in some order. Indeed restrict T to the common four-dimensional direction. It has rank two or four. In rank two exactly one of the four restrictions is constant on radical cosets (the pairing of the full space with the two radical directions has rank two), and the other three are balanced. The total of 36 fixes the counts in both cases.

Let f be the T=0 count in the class where B_F is zero. Then s≥21−f/4≥18. Both matrices run over the same two-dimensional linear space. A rank-four member would add at least 16/8 for J and at least 6/8 for F. When f=12 it adds at least 8/8 for F. Thus s≥21 in either case. All three nonzero members have rank two, so they are decomposable with the two generating forms sharing a linear factor (otherwise the sum has rank four). In suitable w coordinates their quadratic polynomials are

    w₁(c₁w₂+c₂w₃),   c=(c₁,c₂) in the binary two-space.

The two remaining w variables do not occur in J. Otherwise the coefficient of one is a nonzero polynomial in x of degree at most two, active on at least 16 x values and raising the conditional weight there to 1/2. This adds at least four units. Such a coefficient in F would now be affine, nonzero on at least 16 of the 36 points of T=0, again impossible.

## A disjoint-support bound

Thus φ=T(−1)^F depends on only six x bits and three w bits. Put

    e=∑_{x:T=1} (E_w (−1)^F)².

Let a_ξ denote the normalized Fourier coefficients of φ. Those on the 64 x frequencies alone have sum of squares e/64, while the other 448 possible coefficients have sum of squares (28−e)/64. The first set is exactly the support of the normalized transform of r, of magnitude 1/8 there. The normalized X,Z coefficients are disjoint and have magnitudes at most 1/2. Using max(1/8,2u)≤1/8+8u² for u≥0 on the first set, and Cauchy on the rest, we obtain

    4 E[φ X]+2 E[rZ] ≤ 8+e/8+2√(7(28−e)).

The shifted defect identity, keeping the cost of the origin, now yields

    (7/4)s + 1/8 ≤ 21/4 + e/8 + 2√(7(28−e)).                        (3)

The right side decreases on [0,28]. Even e=0 gives s≤18.9286, so f is 10 or 12.

## The forced energy on the 64 frequencies

On each of the four classes, the linear coefficients in w of J and F are initially quadratic in the four residual x coordinates, with common quadratic part for each w coordinate across all classes and both functions. In fact these quadratic parts vanish. If one were nonzero then in the zero-matrix class of J its coefficient would be nonzero at four or more points, costing two extra units over the bound 21−f/4. This is already impossible by (3).

Consider each of the three classes with B_F nonzero, with quadratic part w₁(c₁w₂+c₂w₃). The coefficient in the radical direction (0,c₂,c₁) is affine on the four-space. Wherever nonzero it costs at least an extra 1/4 on T=0. If not identically zero, it is active on at least two points of T=0 there. Indeed the support of any nonconstant affine function meets that quadric in at least two points. In the rank-four case this follows by restriction to a hyperplane, where the rank is two. In the rank-two case these three T sections are balanced, and the Walsh bound of eight gives the same assertion.

For f=12 there is room for at most one class with such a nonzero coefficient by (3) at zero. Each other class with B_F nonzero contributes 8·(1/2)² to e, since its rank-two quadratic signs have mean of magnitude 1/2 throughout. Thus if exactly one coefficient is nonzero, e≥4 and s≥18.5. If none is nonzero, e≥6 and s≥18. For f=10 no such coefficient can be nonzero. The three classes then contribute (28−6)/4 to e, and s≥18.5.

In all cases (3) fails. At e=4 the upper bound is 23/4+2√168 < (7/4)·18.5+1/8. At e=6 it is 6+2√154 < (7/4)·18+1/8. This proves d≤1.
