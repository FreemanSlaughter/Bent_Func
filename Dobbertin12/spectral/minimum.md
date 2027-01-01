# Excluding the minimum-weight cubic defect

Continue with cubic.md. We prove wt(H)≥48, so d1≥36. This excludes w≥1024 for cubic phases with every Walsh coefficient divisible by 32, as detailed at the end.

If H has positive weight below 48, the Reed–Muller weight gap argument in degree9.md with n=11 and d=6 shows its support is an affine five-flat. Choose coordinates (u,z) of lengths six and five in which H depends only on u. Then D=A^{[2]} is the volume form in the six u coordinates, and every coefficient of r mod 8 of degree at least five involving a z coordinate is zero (since r≡Y1−4H mod8).

## Cubic normal form

Write A=A0+Σ z_i P_i+Σ z_i z_j L_ij+B(z), with A0 a three-form on the u variables, P_i two-forms there, L_ij linear there, and B a pure three-form. In particular A0^{[2]}≠0.

Over F₄ the form A0 splits as a sum of two volume forms on complementary three-dimensional coordinate spaces. To prove this, first find a rank-four contraction on the six bits. A rank-two contraction gives coordinates in which A0=a∧x∧y+C, where C uses only the other five coordinates x,y,b,c,d and has nonzero restriction to b,c,d, because A0^{[2]}≠0. If every contraction had rank at most two, the contraction along x (containing a∧y) would force the coefficients of x times two of b,c,d to vanish. Similarly for y. Absorbing the xy terms into a gives a∧x∧y+b∧c∧d, whose contraction in the sum of the a and b directions has rank four. Thus some contraction has rank four.

We can now write A0=a∧α+b∧β+C, with α,β two-forms on four variables and α nondegenerate. The residual three-form C on those four variables is absorbed by a linear shift of a, since wedging with α is an isomorphism from one-forms to three-forms. The polynomial Pf(xα+yβ)=x²+xy+cy² has mixed coefficient one by A0^{[2]}≠0. Over F₄ it has two distinct projective roots, yielding two rank-two forms whose product is nonzero. This proves the splitting. The two summands are determined by the three-form, up to interchange: the vectors giving contractions of rank at most two are exactly the union of the two complementary three-spaces, so the spaces and their volume forms can be recovered.

In the split coordinates write A0=abc+def. The terms of D involving just one z imply A0∧P_i=0, so P_i are mixed two-forms, identifiable with three-by-three matrices. Terms involving two z coordinates give P_i∧P_j+A0∧L_ij=0. The two expressions have disjoint bidegrees in the two triples of coordinates, so both vanish and L_ij=0. Three z coordinates now imply B=0. All these exterior-algebra equalities are valid after scalar extension, either by direct multilinearity or by applying the change of basis to the already obtained wedge identities.

The matrix span has dimension t≤3. For a matrix of rank three in the span, normalize it to the identity. Vanishing of its wedge product with the other matrices forces their off-diagonal entries to vanish and diagonal entries to agree. In rank two, normalize to diag(1,1,0). The same test forces all other matrices to be supported in the top-left two-by-two block. There the wedge pairing is the nonsingular polarization of determinant, so a totally isotropic span has dimension at most two. When all ranks are at most one, a nonzero linear space of matrices of rank at most one has a common left or right factor (a pair with both factors independent would sum to rank two). Thus t≤3, with equality only for a full common-factor space. In the equality case the splitting is defined over F₂: Frobenius cannot interchange the two complementary triples, since this would interchange the common-left and common-right types of the same three-dimensional span.

After an F₂ basis change of the five z coordinates, A involves only 6+t coordinates. The unused z coordinates occur in q at most affinely. Indeed a product of two unused coordinates in q would contribute a nonzero mixed coefficient in r mod8 at degree five by pairing it with A. A product of one unused coordinate with a covector F on the used variables would give the mixed coefficient vector A∧F at that degree. The form A has no linear factor, since such a factor would force A^{[2]}=0. Hence F=0.

## Weight bound on the even slice

Every restriction of T obtained by fixing z has degree-three part A0 on six variables. Its weight is 2 mod 4: expansion of its sign modulo eight gives sum 4 mod8, from precisely the complementary pairs of triples. Its weight is at least eight and cannot be ten by the Reed–Muller gap argument. Therefore w≥32·14=448, giving d0≥197. We record that equality w=448 forces t=0.

In fact any six-bit cubic of weight 14 must be a sum of indicators of two affine three-flats meeting at a point. To see this, some hyperplane section has weight four. Otherwise every section would have weight between six and eight by the minimum weight four, evenness, and the fact that a zero section would leave weight 14 in a five-variable quadratic, which is impossible. This would bound every nonconstant Walsh coefficient by four, contradicting Parseval since the constant one is 36. A weight-four section is an affine two-flat P, so in suitable coordinates the function is 1_P(x)+s Q(x), with Q a quadratic on five bits, and its other section has weight ten. Thus wt(Q)=8 or 12 by the quadratic weights and the distance to 1_P. If wt(Q)=8 it is an affine three-flat meeting P in one point, which gives the assertion.

If wt(Q)=12 then Q has three ones on P, so its polar form is nondegenerate on the direction of P. Choose coordinates x1,x2 there and y1,y2,y3 on its orthogonal complement, P={y=0}. Translating within P gives Q=x1 x2+Q'(y), where Q'(0)=1. Counting yields wt(Q')=2, so a linear change of y gives Q'=(1+y1)(1+y2). The function becomes
    (1+y1)(1+y2)(1+y3+s)+s x1 x2.
Again the assertion follows.

Consequently the cubic top part of such a section is the sum of the two complementary volume forms. Its splitting is unique as proved above, and the quadratic coefficients have no mixed entries in that splitting. If every section had weight 14, taking differences between z-sections would show P_i has no mixed entries for every i. Since P_i is entirely mixed, all vanish and t=0.

## Final bounds

If t≤1 the normalized absolute Fourier sum of r is at most √128, from the at most seven effective variables. This contradicts d0+d1≥197+24=221. If t=2 the sum is at most 16, giving d0+d1≤224. Hence 1+7w/16+24≤224, or w≤454. A cubic in eleven variables has weight divisible by eight, forcing w=448 and thus t=0, a contradiction.

If t=3 take split binary coordinates so that, writing (d1',d2',d3')=(d,e,f) and abbreviating d_i' by D_i,
    A=abc+def+a Σ_i D_i z_i.
Write Q for the quadratic part of q, and λ=Q_bc. The absence of degree-five mixed coefficients in r modulo eight gives
    Q_{z_i,D_j}=(1+λ)[i=j],   Q_{z_i,b}=Q_{z_i,c}=0,
    Q_{z_i,z_j}=0,            Q_{b,D_j}=Q_{c,D_j}=0.
Here is a direct check. Such a coefficient divided by four modulo two counts pairs of quadratic or cubic monomials with the given union. For z_i abc D_j these pairs give Q_{z_i,D_j} plus [i=j] · (1+Q_bc), including the two overlapping triples. For z_i bdef and z_i cdef one gets just Q_{z_i,b} and Q_{z_i,c}. For z_i z_j abc one gets Q_{z_i,z_j}. For z_i a b D_i D_j, j≠i, one gets Q_{b,D_j}, and similarly for c.

At a=1+λ the three z coordinates occur only affinely, leaving at most five effective variables. At a=λ the b,c coordinates occur only affinely, leaving at most six. Hence the normalized absolute Fourier sum is at most √32+8, and d0+d1≤16(√32+8)−32<187, again impossible. This completes the exclusion of wt(H)=32.

## Consequences

If A^{[3]}≠0 then cubic.md already gives d1≥60. If A^{[3]}=0 and all Walsh coefficients of r are divisible by 32 then p is 0, 1024 or 2048. The bounds for p=0 and p≥1024 now exclude w≥1024, using d1≥36. The odd residue branch requires a separate check and is not covered by this last implication.
