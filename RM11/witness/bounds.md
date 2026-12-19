# A lower witness and two restrictions on improvements

For an eleven-variable sign $f$, let $W$ be its unnormalized Walsh transform. The affine distance of its truth table is $1024-\|W\|_\infty/2$.

## A reproducible lower bound

[Kavut and Yücel, §3.1, p. 9](https://arxiv.org/abs/0808.0684) give a nine-variable truth table of nonlinearity 242 and the construction attaining 996 in eleven variables. The included `witness.py` reads their first hexadecimal table starting at the low bit. It checks all 1024 affine functions in dimension nine and all 4096 in dimension eleven. The nine-variable sign $g$ has peak 28. For
$$
 f(x,y,z)=g(x)(-1)^{yz}
$$
the transform factors as $W_f(u,v,w)=2(-1)^{vw}W_g(u)$, giving peak 56. The example has exactly 840 nearest affine functions.

## An obstruction to four-slice constructions

Suppose that on four parallel nine-flats partitioning the input, **every** one of the four slice transforms takes values congruent to 4 modulo 8. This holds in particular for arbitrary independent affine equivalents of the above nine-variable seed, with independent affine sign modulations. Their concatenation has nonlinearity at most 996. There is no peak bound assumed on the slices.

Indeed, if the full peak were below 56, then at any fixed nine-bit frequency the sum of the largest two slice magnitudes would be below 56. One can make those two contributions agree by choosing the two remaining frequency bits, and simultaneously reverse both other terms if needed by multiplying by an affine sign on the four slices. With all magnitudes $4\bmod8$, the two largest then sum to at most 48. If the largest is at most 20, the sum of squares is at most 1600. Otherwise its possible values are 28, 36 and 44. The corresponding sums of squares are at most $28^2+3\cdot20^2$, $36^2+3\cdot12^2$, $44^2+3\cdot4^2$, respectively, all at most 1984. But the average sum of squares is $4\cdot512=2048$ by Parseval.

## Scalar invariance

**Computer-assisted theorem.** If an eleven-variable Boolean function has a linear symmetry of order 23, its nonlinearity is at most 996. For order 89 it is at most 980. Consequently a function beating 996 has no nontrivial symmetry given by field multiplication in $\mathbb F_{2048}$. The same conclusions hold for affine symmetries of these prime orders.

For $h=23,89$, the order of 2 modulo $h$ is 11. An order-$h$ binary matrix in dimension 11 acts irreducibly, since $X^h-1$ has only the trivial factor and factors of degree eleven. Thus it acts as multiplication by some order-$h$ field element in suitable coordinates. An affine symmetry of odd order has a fixed point, the binary sum of the points of any odd orbit, so translation reduces it to the linear case. The multiplicative group has order $2047=23\cdot89$, so every nontrivial subgroup contains an element of one of these orders.

Use $F=\mathbb F_2[X]/(X^{11}+X^2+1)$ and let $a$ be the residue of $X$. The accompanying `scalar.py` verifies that the first 2047 powers of $a$ exhaust the nonzero elements. Write $\lambda$ for extraction of the constant coefficient. The pairing $\lambda(xy)$ is nondegenerate, so it indexes all frequencies. For $L=2047/h$ the orbits off zero are
$$
 C_i=\{a^{i+Lj}:0\le j<h\},\qquad i\bmod L.
$$
Let $f(0)=1$ by global negation and let $z_i$ be the common sign on $C_i$. Put $B=\sum_i z_i$, an odd integer. Then $W(0)=1+hB$, proving $\|W\|_\infty\ge88$ for $h=89$.

Take $h=23$ and suppose $\|W\|_\infty\le54$. Then $B=\pm1$. Write
$$
 p_i=\sum_{x\in C_i}(-1)^{\lambda(x)}.
$$
Direct summation gives eleven $-9$'s, 56 values $-1$, and 22 values $7$. Hence on a nonzero frequency in $C_j$,
$$
 W=1+\sum_i z_i p_{i+j}=1-B+8\sum_i z_i(p_{i+j}+1)/8 .
$$
Exactly 33 summands in the last sum are odd, so $W\equiv9-B\pmod{16}$. This holds also at zero since $W(0)=1+23B$. For $B=1$ every magnitude is at most 40, contradicting Parseval. We must have $B=-1$.

## A forced quartic phase

Reverse $f$ at zero to get a Boolean sign $f'$ with transform $W'=W-2$. Then $W'=8u$ with $u$ odd and $-7\le u\le5$. In particular $u(0)=-3$, $\mathbb E u=-1/8$ and $\mathbb E u^2=32$.

The bit $Q=(u-1)/2\bmod2$ has degree at most three. Indeed every degree-$j$ coefficient of the integer multilinear expansion of a Boolean Walsh transform in 11 bits is divisible by $2^{j+1}$ for $j<11$ and the top coefficient is divisible by $2^{11}$. Expand each character as a product of $1-2x_i$ to see this. Pointwise integral division preserves integral coefficients by inclusion-exclusion. On $Q=0$ the range is $[-7,5]$, while on $Q=1$ it is $[-5,3]$. Therefore
$$
 u^2+2u\le35-20Q,\qquad \operatorname{wt}(Q)\le 2048\cdot13/80<333.
$$
Since $Q(0)=0$ and $Q$ is invariant, $Q(x)=\lambda(c x^{69})$ by the degree-three case of the exponent argument below. If $c\ne0$, then $x^{69}$ ranges over the order-89 subgroup with multiplicity 23 on nonzero inputs. The order-89 periods are $-23,-7,9$ by direct summation. Thus the sign sum of $Q$ is at most $1+23\cdot9=208$, giving weight at least 920. This forces $Q=0$.

Set $\beta=(-1)^{(u-1)/4}$. Its exponent has degree at most four by the same coefficient bound. Also $\beta(0)=-1$. If $t$ marks $u=-3$ or $1$, then direct substitution gives
$$
 u=-1-6\beta+8\beta t,\qquad u^2+2u=35-32t.
$$
Hence $\operatorname{wt}(t)=208$. With $S=\widehat\beta$, Walsh symmetry and $f'(0)=-1$ imply
$$
 84992+8S(0)=-\sum_x\beta(x)W'(x)=-\sum_y S(y)f'(y)
 \le S(0)+\sum_{y\ne0}|S(y)|.
$$

## Finite verification

Every possible sign has the form
$$
 \beta(x)=-(-1)^{\lambda(Ax^{23}+Bx^{69})},\qquad A,B\in F.
$$
To see this, the monomial functions $x^e$ for $0\le e\le2047$ are linearly independent over $F$ by the root bound. Those with binary weight at most four span the degree-at-most-four polynomials, by linearity of squaring and the equality of dimensions. Invariance makes every positive exponent divisible by 23. The only such nonzero exponents of weight at most four are the two doubling orbits of 23 and 69 modulo 2047, each of size eleven. The orbit of 23 has binary weight four and the orbit of 69 has binary weight three. Binary-valuedness forces conjugate coefficients by squaring, giving precisely two trace terms. Using $\lambda$ instead of the trace is equivalent by nondegeneracy of the field trace pairing.

Scaling the input only permutes the transformed coefficients and fixes zero. Thus for $A\ne0$ one can take $A=a^j$ with $0\le j<23$, absorbing a 23rd power by scaling. Including $A=0$ gives $24\cdot2048=49152$ cases. In each, `scalar.py` takes one bit per orbit for the set $Z$ where $\beta=+1$, so
$$
 S(0)=-1+23(2|Z|-89),\qquad S(a^j)=2\sum_{i\in Z}p_{i+j}.
$$
It computes the maximum of $23\sum_{j=0}^{88}|S(a^j)|-7S(0)-84992$ as **$-2944$**, contradicting the preceding inequality. This verifies the order-23 conclusion without classifying arbitrary eleven-variable functions.

## A bound on the entire affine stabilizer

**Corollary.** If a word in eleven variables has affine distance greater than 996, the stabilizer of its coset modulo $RM(1,11)$ under input affine permutations has order divisible only by $2,3,5,7,11$.

For an odd prime $p$, a stabilizer element of order $p$ has a fixed point by orbit summation. Put that point at zero. For the Boolean exponent $F$ of the sign, its linear action $T$ gives $F(Tx)+F(x)=\ell(x)$ with $\ell$ linear since the constant vanishes. On the fixed space $\ell$ vanishes, so it factors as $\ell(x)=d((T+I)x)$ for a linear $d$. Replacing $F$ by $F+d$ restores invariance and preserves its distance.

By Cauchy's theorem on finite groups, it suffices to exclude possible prime orders. The odd prime divisors of the affine group divide $\prod_{i=1}^{11}(2^i-1)$. Those above 11 are $17,23,31,73,89,127$. The scalar argument excludes 23 and 89. For each remaining order $p$ the space is the direct sum of the fixed space $Y$ of dimension $c$ and the image of $T+I$. Indeed $X^p-1$ is squarefree. Each nontrivial irreducible summand has dimension $\operatorname{ord}_p(2)$ since the conjugates of a nontrivial root are its successive squares. This gives the following table.

| $p$ | $\operatorname{ord}_p(2)$ | Possible $c$ | Peak lower bound |
| ---: | ---: | ---: | ---: |
| 17 | 8 | 3 | 60 |
| 31 | 5 | 1 or 6 | 60 or 240 |
| 73 | 9 | 2 | 144 |
| 127 | 7 | 4 | 504 |

To prove the table, fix $y\in Y$ and sum the sign on its coset of the complementary space. The result is $A(y)+p C(y)$ where $A(y)=\pm1$ is the sign at the fixed point and $C(y)$ is odd, since all remaining points make an odd number of $p$-cycles. The transform of this sum consists of actual spectral coefficients, those whose frequencies vanish on the complement. Thus the peak is at least $(p-1)2^{c/2}$ by Parseval. For $c=1,3$ use also that $\widehat C$ has even entries and root mean square at least $2^{c/2}$. The peak is at least $2p\lceil 2^{c/2}/2\rceil-2^c$ by subtracting the bound on $|\widehat A|$. These prove all entries and finish the corollary.

## Derivative obstruction without a symmetry assumption

Using the nine-variable covering radius theorem of [Li](https://arxiv.org/abs/2611.00890) or [Wang, Lou and Wang](https://doi.org/10.66977/xsci.2610.001i), one gets a restriction for every function improving on 996. In **every** parallel partition into four nine-flats the sign tables of two different slices, identified by any translation, must have Hamming distance between 3 and 509 inclusive.

To see this, take two slices $g,h$ with the same choice of coordinates on their common direction. Translation or sign reversal of either table does not change individual Walsh magnitudes. As in the four-slice argument,
$$
 |\widehat g(u)|+|\widehat h(u)|\le54
$$
at every frequency. Set $j=(g+h)/2$ and suppose the tables differ on $d\le2$ sites. Then $j$ has precisely $d$ holes where its value is zero, with $\|\widehat j\|_\infty\le27$. At $d=0$ this contradicts the nine-variable result. At $d=1$ or $2$, all coefficients of $\widehat j$ have parity $d$. Hence every completion of the holes by signs has peak at most $27+1=28$ or $26+2=28$ respectively. Choose a completion with an odd number of negatives. Its coefficients are $2\bmod4$, so its peak is at most 26, impossible. Negating one slice gives the opposite bound.

Consequently for any nonzero input direction, on every affine hyperplane parallel to that direction the Boolean first difference must take each binary value at least six times. Indeed the 1024 points pair into 512 parallel pairs, parametrized by a nine-flat. This excludes any affine first difference on the full input space, since its linear part vanishes on the direction and its level sets would violate this bound. It also excludes invariance under a transvection, since on the hyperplane it moves, the associated difference is identically zero.

## Improvement at peak 48

In either branch B1 or B2, where $16\mid W$, $|W|\le48$ and the even positions of $W/16$ are empty or an affine eight-flat, the preceding distance bound improves to **8 through 504**.

Choose the two-bit complement of the common direction so that the slices are at $00$ and $10$, with their chosen translation. A global sign modulation can implement the desired relative sign. Then
$$
 \widehat j(u)=\frac{W(u,0,0)+W(u,0,1)}4.
$$
Thus $4\mid\widehat j$ and $|\widehat j|\le24$. As before, filling one to five holes would allow a sign of odd weight and peak at most 29, hence at most 26. The number of holes is even by the divisibility. We show six holes are impossible.

The parity of $\widehat j/4$ is the restriction of a first difference of the parity of $W/16$. A difference of the indicator of an affine eight-flat in eleven variables either vanishes or marks the union of two parallel eight-flats, which is an affine nine-flat. Its indicator is a product of two affine factors. Upon restriction its polar rank is at most two.

Write $D$ for the set of holes. Since $\widehat j$ is divisible by four, its linear frequency coefficients $-2\sum_x x_i j(x)$ are divisible by four. As $j$ is odd off $D$, this means $\bigoplus_{x\in D}x=0$. The quadratic coefficients of $\widehat j/4$ modulo two are $\sum_{x\in D} x_i x_l$ for distinct $i,l$. Thus the polar matrix is $\sum_{x\in D}xx^t$ including the zero diagonal. It is unchanged by translating $D$. If $|D|=6$, translate one hole to zero. The remaining five points have sum zero with no proper nonempty subrelation, because any such relation or its complement would use at most two distinct nonzero points. In suitable coordinates these are four unit vectors and their sum. Their polar matrix has a single nonzero block $I+J$ of size four, with $J$ all ones. This block is invertible, contradicting the rank bound.
