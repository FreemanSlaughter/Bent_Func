# A small-hole obstruction in nine variables

**Lemma.** Let $A$ take values $0,\pm1$ on nine bits, with Walsh coefficients divisible by eight and bounded by 24 in magnitude. Then $A$ has at least sixteen zeros.

**Application to the eleven-bit all-odd branch.** If $|W_f|\le48$ and $W_f/16$ is odd everywhere, every nonzero derivative of $f$, on any ten-flat whose direction contains the derivative direction, takes **each** of its two values at least 32 times. To see this, use coordinates $(x,w,v)$ with the flat $v=0$ and the derivative taken in the $w$ direction. For either choice $a=0,1$ set
$$
 A(x)=\tfrac12\big(F(x,0,0)+(-1)^a F(x,1,0)\big),
 \qquad F=(-1)^f.
$$
Then $\widehat A(u)=(W_f(u,a,0)+W_f(u,a,1))/4$ satisfies the lemma. Every zero accounts for two points with derivative $1+a$. This also strengthens the elementary exclusion of derivatives constant on a hyperplane.

## Proof of the lemma

Write $Z=[A=0]$, $k=\operatorname{wt}(Z)$ and $E=1+\widehat A/8\bmod2$ for the indicator of the even quotients. Suppose $k<16$. If $k=0$, the nine-variable covering radius 242 ([Li](https://arxiv.org/abs/2611.00890), [Wang, Lou and Wang](https://doi.org/10.66977/xsci.2610.001i)) already rules out peak 24.

The integer coefficient of a frequency monomial $u^I$ in $\widehat A$ is $(-2)^{|I|}\sum_{x:x_I=\mathbf 1}A(x)$. Every coefficient is divisible by eight by integer inclusion-exclusion. Thus the binary moments of $Z$ through order two vanish, and $Z$ has degree at most six. Indeed these moments are sums of coefficients on supersets of the complementary sets. Also $E$ has degree at most three and its cubic coefficients are precisely the third moments of $Z$, by reducing the displayed coefficient formula after dividing by eight. This statement holds in any dual bases.

Parseval gives
$$
 5\operatorname{wt}(E)\le 9\cdot512-\sum_u (\widehat A(u)/8)^2=512+8k.
$$
So $\operatorname{wt}(E)<128$. We use the Kasami–Tokura classification of weights below twice the minimum distance (T. Kasami and N. Tokura, *On the weight structure of Reed–Muller codes*, IEEE Transactions on Information Theory 16, 1970, 752–759) for binary Reed–Muller codes. In its usual normal forms a degree-$r$ word below this threshold is either a minimum flat, a product of $r-2$ variables with a sum of $j\ge2$ disjoint pairs, or a product of $r-j$ variables with a sum of two disjoint $j$-fold products for $j\ge3$. The forms are up to affine equivalence and use distinct variables across the displayed blocks.

Applied to $Z$ in $RM(6,9)$ this gives only $k=8,12,14$. For $k=8$ it is an affine three-flat. Otherwise it is the symmetric difference of two affine three-flats meeting in a line ($k=12$) or a point ($k=14$). Translate so all flats in the description pass through zero. For a three-space with coordinate basis vectors $i,j,l$, its sole nonzero third moment is $ijl$. Hence, in dual coordinates adapted to the flats, the cubic part of $E$ is respectively
$$
 u_1u_2u_3,\qquad u_1(u_2u_3+u_4u_5),\qquad u_1u_2u_3+u_4u_5u_6.
$$
In particular $E$ is nonzero.

## Identifying the frequency flats

These three top parts force $E$ to be a translate of the displayed polynomial with no further lower terms. Here are the details, since separate affine equivalence on the two sides would not suffice.

Apply the same classification to $E$ in $RM(3,9)$. The dimension of the space of linear forms used by the cubic part (equivalently the codimension of its contraction radical) distinguishes the three cases. They have dimensions $3,5,6$. For one variable times a sum of $j$ pairs the dimension is $2j+1$, and for a sum of two disjoint triple products it is six. These dimensions follow by contracting the alternating third derivative with each coordinate direction. Thus the normal forms of $E$ must be precisely the indicated types, with the same space of linear forms.

- In the first case $E$ is the indicator of a translate of the annihilator of the input three-space.
- In the second case $u_1$ is intrinsic. It is the unique nonzero linear form whose exterior product with the cubic part vanishes, as one sees by testing the five basis elements. Thus $E$ is supported on a slice $u_1=b$. There it is a quadratic in $u_2,\ldots,u_5$ with quadratic part $u_2u_3+u_4u_5$. Translation removes its linear part by nonsingularity. A complementary constant is impossible since it would give weight $10\cdot16=160$. This gives the claimed translate.
- In the third case the two triples of linear forms span intrinsically determined three-spaces, up to exchange. Indeed the directions whose contraction gives polar rank at most two are exactly the union of the two annihilators. A contraction nonzero on both triples has rank four. The maximal subspaces in this union are the two annihilators, since a subspace in a union of two subspaces lies in one of them. Hence the two affine triples in the classified word define cosets of these same annihilators. They have a common point by independence of the six linear forms and therefore are simultaneous translates of the two coordinate annihilators.

Consequently the support of $E$ is a translate by one vector $u_0$ of the annihilator in the first case, or of the symmetric difference of the two annihilators in the other cases. For instance $u_1(u_2u_3+u_4u_5)$ is the symmetric difference of the two triple conditions that all three specified bits equal one.

## Filling the holes

For one three-space $L$, set $B(x)=(-1)^{u_0\cdot x}1_L(x)$. For two spaces $L,M$ use $B(x)=(-1)^{u_0\cdot x}(1_L(x)-1_M(x))$. Then $B$ has magnitude one on the holes and zero elsewhere. Its transform has magnitude eight exactly on $E$, vanishing elsewhere. Since $|\widehat A|\le16$ on $E$, the Boolean sign $A+B$ has peak at most 24. This contradicts the nine-variable covering radius and proves the lemma.
