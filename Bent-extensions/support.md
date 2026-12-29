# A cubic extension would need at least eight independent linear coordinates

Freeman Slaughter · University of South Florida · fslaughter@usf.edu

**Theorem (computer-assisted).** Let $F$ be the [specified quadratic (14,6)-bent map](quadratic14.py). If $(F,g)$ is bent then $g$ has degree three and its cubic part has support dimension at least eight. It remains cubic on every affine hyperplane. The proof excludes arbitrary lower terms and arbitrary input coordinate changes.

Here support dimension means the least number of independent linear forms needed to express $g$ modulo functions of degree at most two. Equivalently it is the codimension of the radical of the alternating trilinear form
$$
 T(a,b,c)=\Delta_a\Delta_b\Delta_c g(0).
$$
Indeed, take coordinates adapted to the radical. No cubic coefficient involving a radical basis vector can occur, and the common kernel of any set of supporting linear forms is contained in the radical.

The [degree reduction](reduction.md) leaves only cubics. The [quadratic replacement lemma](factor.md) excludes every cubic part with a linear factor, including every part of support at most five. A restriction of a cubic to an affine hyperplane has degree below three exactly when its top part has the defining linear factor. This proves the hyperplane assertion.

## 1. A necessary condition on the divided square

Identify the top part of a degree-$d$ Boolean polynomial with an element of $\bigwedge^d V^*$ on $V=\mathbb F_2^{14}$. When taking a product in the sum of the degrees, repeated variables contribute zero. Write $C$ for the cubic part, $B_i$ for the degree-two part of $F_i$, and $\Gamma(C)$ for the six-form obtained by summing the products of **unordered pairs** of distinct cubic monomials in $C$, omitting pairs with a shared variable.

This divided square satisfies $\Gamma(C+D)=\Gamma(C)+\Gamma(D)+C\wedge D$. It vanishes on a decomposable three-form. To see the latter, restrict to any six coordinate axes. The corresponding coefficient of the divided square is half the weight of the cubic on those six bits, modulo two. Each single monomial has weight eight and intersections of two have odd size exactly for complementary triples. Adding lower terms does not change the half-weight parity, by the same count. A product of three linear forms has weight zero or a multiple of eight. The identity and vanishing on decomposables show that the operation commutes with linear substitution, by expressing any cubic as a sum of decomposable forms.

For every three distinct output indices $i,j,k$ we claim
$$
 \Gamma(C)\wedge B_i\wedge B_j\wedge B_k=0.
$$
By the [weight argument](orbit.md), $g x_a x_b F_iF_jF_k$ has weight divisible by four for distinct input coordinates $a,b$. The weight of each individual monomial of $g$ multiplied by the test is divisible by four by Section 2 of [the reduction](reduction.md). Only pairwise intersections of two cubic monomials can reach degree 14. Their total parity is exactly the top coefficient of the displayed product wedged with $x_a\wedge x_b$. Varying $a,b$ proves the claim.

**Consequence.** If $\Gamma(C)$ is a nonzero product of six independent linear forms, their common kernel $W$ has dimension eight. In coordinates adapted to these forms, the displayed equations say that all twenty alternating six-forms $B_i\wedge B_j\wedge B_k$ restrict to zero on $W$.

## 2. The eight-space search

[The enumerator](eightspace.cpp) proves that no such $W$ exists for this $F$. Fix the span of the first eleven coordinate vectors. Its intersection with any eight-space has dimension at least five. Enumerate each five-space $L$ in that fixed eleven-space by a unique reduced row echelon basis $v_1,\ldots,v_5$, with low pivots first. The expected number is
$$
 \prod_{i=0}^{4}\frac{2^{11}-2^i}{2^5-2^i}=3,548,836,819.
$$

For each $L$, let $U$ be the nine-space spanned by the nonpivot coordinate vectors in $V$. Writing $\Omega$ for the vector of twenty six-forms, contract it to the map
$$
 u\longmapsto\Omega(v_1,v_2,v_3,v_4,v_5,u),\qquad u\in U.
$$
If $L\subset W$, the three-space $W\cap U$ is in its kernel. Thus rank at most six is necessary. Exactly **11,468** five-spaces pass. In each surviving kernel enumerate all reduced triples, testing $\Omega$ on every choice of four old and two new vectors, and of three old and three new vectors. These and the kernel tests exhaust the six-element subsets of the proposed basis. The count of completed bases is **zero**.

The program packs the twenty coefficients into a word and updates contractions by linearity in Gray order. [The driver](subspaces.py) obtains the six-form coefficients directly from truth tables. The coefficient at a six-set is the parity against the product of the eight complementary input bits.

It follows that $\Gamma(C)$ cannot be nonzero and decomposable in any support dimension. In support at most seven, every nonzero six-form is decomposable, by duality with vectors in dimension seven. Hence it suffices to treat $\Gamma(C)=0$ below.

## 3. The six-coordinate case with zero divided square

In dimension $s=6$ or $7$, choose a vector with nonzero contraction of $T$ as the first basis vector. Put its alternating bilinear contraction on the remaining coordinates in symplectic normal form. Thus all monomials through the first bit sum to
$$
 x_0(x_1x_2+\cdots+x_{2r-1}x_{2r}),\qquad
 1\le r\le\lfloor(s-1)/2\rfloor .
$$
The other $\binom{s-1}{3}$ cubic coefficients are unrestricted. These lists cover all possibilities, with repetitions up to equivalence.

[The six-coordinate check](classify.py) inspects $2\cdot 2^{10}$ lists. Of these, 1,024 have nonzero divided square and 208 more have smaller support. In each of the remaining 816 cases there is a three-dimensional subspace $D$ with $T(D,D,V)=0$ in the six-dimensional quotient. Specifically, the span of the nonzero directions whose contraction has a four-dimensional radical has dimension three and has this property. The checker verifies both facts directly.

The inverse image $H$ of $D$ in the full input space has dimension eleven. Choose three linear coordinates $z=(z_1,z_2,z_3)$ cutting out $H$ and a complementary parametrization by $h\in H$. Each $g+u\cdot F$ has the form
$$
 q(h)+L(z)(h)+p(z).
$$
Here $q$ is quadratic and $L$ takes values in $H^*$. The three quadratic coefficients of $L$ are independent because the map $D\to\bigwedge^2(\mathbb F_2^6/D)^*$ induced by $T$ is injective. Its kernel would be in the radical of the six-dimensional form.

**Claim.** The polar rank of $q$ is at most eight for each $u$. Otherwise the rank is ten with one-dimensional radical generated by $r$. At a fixed frequency $v\in H^*$, take the partial Walsh transform over $h$. Its eight entries indexed by $z$ are supported on
$$
 L(z)(r)=q(0)+q(r)+v(r)
$$
and have magnitude 64 there, by summing the autocorrelation of the quadratic. Transforming over $z$ must give eight values of magnitude 128. Parseval forces four nonzero entries. Their positions form an affine plane, since four affinely independent points allow interpolation of the four signs by an affine function and give a Walsh magnitude of 256. On this plane the number of negative signs is odd, as their sum is $\pm2$ after division by 64.

Replace $v$ by $v+P_q(w,\cdot)$ for arbitrary $w\in H$. Translating $h$ by $w$ shows that the support is unchanged and the signs are multiplied, up to a common sign, by $(-1)^{L(z)(w)}$. Odd parity both times forces the sum of $L(z)$ on the plane to be zero. But summing a quadratic on a plane evaluates its polar on two independent directions. The three independent coefficients of $L$ cannot annihilate their nonzero exterior product. This proves the claim.

Every ten-dimensional Pfaffian of the polar pencil on $H$ now vanishes for every $u$. Summing the Pfaffian over the five selected coefficient bits with the sixth set to zero extracts the coefficient of their product. Each Pfaffian term uses five entries, so the extracted coefficient is exactly the corresponding coordinate of the exterior product of those five restricted output forms. Thus all six fivefold products vanish in degree ten on $H$. Equivalently, for every input linear form $\ell$ and every five-set $S$,
$$
 \left\langle \prod_{i\in S}F_i,\ z_1 z_2 z_3\ell \right\rangle=0.
$$

[The second enumerator](linked.cpp) seeks a reduced triple of independent defining forms. For each reduced pair of first rows whose second pivot leaves room for a third, it contracts the six four-forms in the last display with that pair. The two rows lie in the common kernel. Rank twelve therefore precludes a third row. At lower rank the program tests every allowed third row. It checks **44,722,860** pairs and finds **zero** triples.

## 4. The seven-coordinate case with zero divided square

Use the same normalization with $s=7$. [The checker](seven_check.cpp) runs through $3\cdot 2^{20}$ lists. The zero divided square condition leaves 14,720 lists of smaller support and 35,968 of full support. For each full-support list $C$, solve for a quadratic $Q$ on the seven coordinates from
$$
 P_Q(a,b)=C(a)+C(b)+C(a+b)
 \quad\text{whenever}\quad T(a,b,\cdot)=0 .
$$
These are equations in 21 coefficients over the binary field. Each independent pair need only be tested once per two-space, since both sides depend only on its three nonzero points. Dependent pairs give tautologies. **All 35,968 systems are consistent.** Consequently $C+Q$ meets the [replacement criterion](factor.md). Pulling back to the original inputs would turn an extending bit into a quadratic extension, which is impossible.

This finishes the proof of the support bound. A cubic with larger support might still extend $F$. It must pass the [orbit test](orbit.md) as well.

## Reproduction

Use Python 3.10 or newer and g++ with OpenMP support from this directory.

~~~bash
set -eo pipefail
OMP_NUM_THREADS=4 python3 -B subspaces.py | diff -u subspaces.txt -
~~~

The full search takes several minutes. The [reference output](subspaces.txt) lists every count. The driver builds temporary executables and propagates failed checks.
