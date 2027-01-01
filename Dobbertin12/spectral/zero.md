# The zero even residue, with quadratic phase

Assume the notation of the degree-nine notes with T=0. Let b=wt(H0), c=wt(H1), and z0,z1 be the respective numbers of positions where Y0=0 and Y1=r. As in rank2.md let e=sum δ. Then

    3(b+c)/4 + z0+z1 = 480−e/2,   z0≥1,   28e ≥ 768−c.

By translation and the quartic lemma on each radical slice we have wt(H0(a)+H1(a+t))≥464 for every t. Thus

    b+c−bc/1024 ≥ 464.                                            (1)

We prove c≥192. The main ingredient is a support bound for the zeros counted by z1.

## A moment bound

On any affine subspace where H1 vanishes we can write Z=(Y1−r)/8, taking values 0,±1. The zero indicator is 1+Z modulo two. On any nondegenerate 2k-space inside this subspace its top part is the sum of all products of three distinct paired monomials, in standard symplectic coordinates. Here k is 4 or 5. Indeed, the integer multilinear coefficients of orders six and higher in Y1 are divisible by 16, even after affine restriction. To see this directly write the restricted Walsh sum as a sum of signs times products of factors 1−2a_i. For each order j≥6, division by eight leaves a multiple of 16 since the six independent conditions still leave an even number of signs. Expansion of r modulo 16 gives the asserted leading part.

On an eight-space this zero set has size at least 10. On a ten-space it has size at least 66. To prove both, use the evaluation vectors of all polynomials of degree ≤k−3 on the zero set S. In eight variables the Gram matrix over F₂ of linear coordinates exchanges the four pairs, hence has rank eight. The constant vector is in the radical of the span, and nonzero. In ten variables the Gram matrix of the 45 squarefree quadratic monomials has rank 44. Two monomials pair to 1 precisely when disjoint and together forming two full pairs. Thus there is a permutation block of size 40, and the remaining block is the 5 by 5 all-ones matrix plus the identity. These formulas follow by summing the product of the monomials and the zero indicator over the binary cube. Only the coefficient of full degree contributes.

In dimension ten all 11 affine monomial evaluations are in the radical and independent. Indeed if S lay in an affine hyperplane, by a linear symplectic change of variables we could take its equation to be x₁=constant. Its indicator would then be an affine factor in x₁ times a polynomial in the remaining coordinates of degree at most five, contrary to the leading term containing products of three pairs disjoint from the first. For any subspace E of the binary space on S with Gram rank r and radical dimension l we have |S|≥r+2l since E-perp contains the radical. This gives the claimed bounds.

## Excluding weights zero and 128

If c=0, two disjoint nondegenerate ten-flats give z1≥132. As b≥464 this contradicts the defect identity. Otherwise c≥128. By the weight gap argument in degree9.md, c<192 implies H1 is the indicator of an affine seven-flat J. By (1) we have b≥384 and so z1+e/2≤95.

Consider the 15 affine hyperplanes disjoint from J. Every point outside J belongs to eight of them. Each hyperplane has rank at least eight, hence contains at least 40 zeros by partitioning into four nondegenerate eight-flats. If the radical line of B is not contained in the direction of J, eight hyperplanes have rank ten. Then z1≥(8·66+7·40)/8=101, impossible. Otherwise z1≥75, so e≤40.

In the latter case J projects to a six-flat J' on the ten-dimensional quotient by the radical. In the notation of rank2.md, L is at least 2 there. Therefore Kδ≥12 on J'. If B on J' has rank 2j then each column of K has sum on J' bounded in absolute value by 64/2^j, by the quadratic Walsh formula. Hence e≥12·2^j. Since e≤40, the rank is at most two. It is also at least two by dimension, so the direction of J' is coisotropic (it contains its four-dimensional symplectic perpendicular). Choose symplectic coordinates (x,y) making J' a translate of x₁=⋯=x₄=0.

On either ten-dimensional radical slice H0 has quartic part C₅+x₁x₂x₃x₄. The proof of the quartic lemma in lift/reduction.md still gives weight at least 232. In fact all estimates there are fiberwise in y and are independent of the terms involving x alone. Thus b≥464. Together with c=128 and z1≥75 this already exceeds the budget of 480. This proves c≥192.

## Improving the threshold to 256

We use the classical Kasami–Tokura theorem on binary Reed–Muller words below twice the minimum distance (T. Kasami and N. Tokura, On the weight structure of Reed–Muller codes, IEEE Trans. Inform. Theory 16 (1970), 752–759). Its degree-four, eleven-variable specialization gives the following possibilities for 192≤c<256 in suitable affine coordinates. The letters used to describe these forms are independent affine coordinates.

* H1 = l₁l₂ times a sum of j paired products, 2≤j≤4, of weight 192, 224 or 240.
* H1 = a product of 4−j coordinates times the sum of two products of j coordinates each, 2≤j≤4. The weights are again 192, 224 or 240.

If H1 has a common affine factor, restrict H0 to either of the two hyperplanes where that factor is fixed. H1 has degree ≤3 there, so the quartic part of H0 restricts to the divided square of a form of rank ≥8. Thus b≥2·4·46=368. On the hyperplane where the factor is zero we have z1≥40 by the moment bound. If c≥224 this already contradicts the defect identity. If c=192 there are two common factors, so there are three disjoint-from-support hyperplanes coming from their linear parts. Each point off their common active flat is counted twice. Hence z1≥60, and 3(368+192)/4+60+1>480.

The remaining form is the sum of two products on disjoint coordinate sets of size four. Write A,D for the independent four-dimensional subspaces of linear forms defining those two products. We have c=240. For each nonzero form from each group, choose its affine level excluding the active flat of the corresponding product. Intersecting these two levels gives a nine-flat on which H1=0. It contains eight parallel nondegenerate six-flats for B. Their zero indicators from the moment argument have degree-six coefficient 1, so each contributes at least one point. Each ambient point belongs to at most 8·8 of these 225 nine-flats. Consequently z1≥29, and e≥528/28 by the second moment estimate.

If some linear form in A or D does not annihilate the radical of B, take the two ten-dimensional hyperplanes defined by it. On either one, B is nonsingular. One product has degree at most three and the other gives at most a decomposable quartic. Thus on that hyperplane H0 plus any translate of the remaining product has top part C₅. If its four factors are independent, averaging the weight over the translates gives 64+(7/8)wt(H0 on the hyperplane)≥232, so the weight there is at least 192. If dependent, the 232 bound applies directly. Thus b≥384, impossible.

Both A,D now descend to the ten-dimensional quotient by the radical. Identify forms with vectors by the nonsingular alternating form on the quotient. If there is a pair, one in A and one in D, with pairing 1, their four common level sets have polar rank eight. On each such nine-flat both quartic products drop in degree, giving b≥4·2·46=368. Again the budget is exceeded.

Thus A and D are mutually perpendicular. Their direct sum has rank at least six, so one of them, say A, has rank four and the other has rank two or four. Fix the radical coordinate and fix a nondegenerate pair from A. On each resulting eight-flat the top part of H0 is C₄ plus the volume form of D. If D has rank two, choose a Lagrangian subspace of linear forms containing a totally isotropic three-space of D, and use it for the x coordinates in a symplectic splitting (x,y). The extra monomial has y-degree at most one, so the 46 bound still holds. This gives b≥368.

If D has rank four, the weight on each eight-flat is at least 38 by the lemma below, so b≥304. On the ten-bit quotient the support of H1 is the symmetric difference of two six-flats meeting in a two-flat. The six-flats have nonsingular restricted polar forms. On either one Kδ≥12 at 60 points and Kδ≥−4 at the remaining four since L≥0. A column of K sums to ±8 on this six-flat. Hence 8e≥60·12−4·4=704, or e≥88. But now

    3(304+240)/4 + 1 + 29 + 88/2 = 482 > 480.

This proves c≥256.

### Eight-variable lemma

Split a symplectic eight-space as D and its perpendicular, with four coordinates x,y respectively. The quartic in question is equivalent in top degree to

    P(x)Q(y)+y₁y₂y₃y₄,

where P,Q are nonsingular quadratics on four variables. Indeed the divided square on D cancels against the volume form.

If there is a pure cubic in x it can be put in the form x₁x₂x₃. Every x-fiber has weight at least two. Some quadratic coefficient involving x₄ is Q(y) plus an affine function, nonzero on at least six y. Each such fiber has weight at least four by differentiation in x₄. This gives at least 44.

Otherwise the alternating matrix of the x-fiber is Q(y)J+M(y), where J is nonsingular and M affine. If the image of M is not contained in the span of J, the zero fibers of this matrix lie in a proper affine hyperplane and must there satisfy Q(y) plus an affine function equals zero (apply a functional taking J to 1). Since Q restricts to rank two on a hyperplane, at most six such fibers exist. Thus the weight is at least 10·4=40.

In the remaining case the function has form

    P(x)Q'(y) + a(y)·x + c(y),

where Q' is Q up to affine terms, a has degree at most two, and c has degree four. Each y in the support of Q' contributes at least six. For a total below 38 the support therefore has size six. Every other fiber must be zero, since a nonzero affine fiber costs at least eight. Each component of a is supported on that six-set and is therefore 0 or Q'. Indeed if a proper nonempty subset supported a nonzero quadratic, so would its complement within the six-set, contradicting the minimum weight four. Hence the same linear term in x occurs throughout the six active fibers. All six must choose the same constant bit to attain weight six, since the complementary choice costs ten. But then c has even weight, contradicting degree four in four variables. This proves the lemma.
