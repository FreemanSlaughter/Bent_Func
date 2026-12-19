# A cubic residue and a gap at 64 small coefficients

Consider the all-odd case of a word of nonlinearity 1000. Write $F$ for the Boolean sign on eleven bits, $H$ for unnormalized Walsh transformation, and
$$
 HF=16P,\qquad P=3s-4h,\qquad h=st,\qquad t=[|P|=1]
$$
with $s$ a sign. Parseval gives $|t|=256$. Assume $s$ has Boolean degree at most three, as it must when $F$ has Boolean degree at most six. This section treats the case $S=Hs\equiv16\pmod{32}$ throughout. For cubic $s$ this and divisibility by 32 are the only possibilities. Set
$$
 r=S/16,\qquad A=(-1)^{(r-1)/2}.
$$
Here $A$ is quadratic. Indeed the degree-$j$ coefficients of the multilinear expansion of $S$ are divisible by $2^{j+\lceil(11-j)/3\rceil}$. They are $(-2)^j$ times sums of cubic signs on the remaining bits. Expanding a cubic sign into products of monomial signs shows the asserted divisibility since each selection of $k$ monomials contributes a multiple of $2^{k+\max(0,11-j-3k)}$.

**Theorem.** The polar rank of $A$ is 6, 8 or 10. At rank 10 let $D$ be the ten-flat supporting $HA$ and put $\alpha=HA/64$ there. The complementary ten-flat has **at least 68** small coefficients, and
$$
 \frac{1}{1024}\sum_{D}s\alpha\le-\frac{17}{64}.
$$
The next argument describes the equality obstruction at 64 without any classification of ten-variable cubic forms.

## Two secants

Write $y=Ar$ and $X=AF$. We have $y\equiv1\pmod4$, $\mathbb E y^2=8$, $\mathbb E Xy=5/2$, the last by $\mathbb E sP=5/2$. For $X=1$ use the lower chord inequality $y^2\ge6y-5$ valid on this residue class. For $X=-1$ use $y^2\ge-2y+3$ and $y^2\ge-10y-21$ successively. These give
$$
 y^2\ge4Xy+2y-4X-1,\qquad y^2\ge8Xy-2y+8X-13.
$$
Thus
$$
 \mathbb E(y-2X)\le-1/2,\qquad \mathbb E(y-4X)\ge-1/2.
$$
It follows that $\mathbb E X\le0$ and $\mathbb E y\le-1/2$. Since $\mathbb E y=\mathbb E s(HA)/16$ and $\mathbb E|HA|=2^{k/2}$ for polar rank $k$, we have $k\ge6$. At ranks 6 and 8 the mean of $s$ times the dual sign on the support of $HA$ is at most $-1$ and $-1/2$, respectively.

At rank 10 write $\beta=\mathbb E_D s\alpha$ and $\tau=\mathbb E_D h\alpha$. Then $\mathbb E y=2\beta$ and $\mathbb E X=3\beta/4-\tau$ by Walsh symmetry. Thus $\beta+4\tau\le-1$. If $m$ counts the marked sites outside $D$, then $|\tau|\le(256-m)/1024$, proving $\beta\le-m/256$.

## The complementary ten-flat

Use dual coordinates putting $D$ at last frequency bit zero, so $A$ is independent of the last input bit. We can achieve this by a frequency translation if needed, which multiplies $r,F,A$ by the same character. Write subscripts zero and one for the two frequency slices. Let $\sigma_0,\sigma_1$ be the half-sum and half-difference of the corresponding input signs. These are ternary with $\sigma_0^2+\sigma_1^2=1$. In ten variables
$$
 H\sigma_j=8P_j,\qquad Hs_0=16a,\qquad Hs_1=32b.
$$
Indeed $r$ on the two input halves is $a\pm2b$, each congruent to $A\bmod4$. Hence $a$ is odd and $b$ integral. The parity $Q$ of $b$ is quadratic by the preceding coefficient bound in ten variables.

Set $M=\sum\sigma_1^2$. Parseval and the inner product with $s_1$ give
$$
 M=576-m/2,\qquad \sum b^2=1024,\qquad \sum b\sigma_1=768-m.
$$
Therefore for $w=\operatorname{wt}(Q)$,
$$
 M-w\le\sum(b-\sigma_1)^2=64+3m/2,\qquad
 w\le\sum(b-2\sigma_1)^2=256+2m.
$$
This proves $m\ge64$. Also $4\mid m$ since the original sign has even weight, hence an even number of opposite pairs.

Assume equality $m=64$. Then $w=384$. Equality in the parity bounds forces $b=\sigma_1=\pm1$ on $Q=1$, and $b=2\sigma_1$ elsewhere. The quadratic weight formula allows coordinates where $Q$ is $Q(u)=u_1u_2+u_3u_4$ on four bits $u$, ignoring six bits $v$. Affine changes on these ten input coordinates just permute the two frequency slices and modulate their signs in common, preserving cubic degree and the rank of $A$ on the ten bits.

## Four-bit projections

For $Q(u)=1$ we have $\sigma_0=0$. Furthermore,
$$
 \sum a^2=4096,\qquad \sum \sigma_0^2=480,\qquad
 \sum a\sigma_0=\frac12\sum s_0P_0=1152.
$$
On the support of $\sigma_0$ the odd integer $a\sigma_0$ satisfies $(a\sigma_0)^2\ge4a\sigma_0-3$. Thus that support uses at least $3168$ units of squared energy. The other $160$ sites outside $Q=1$ each use at least one, so
$$
 \sum_{u:Q(u)=1,v}a(u,v)^2\le768.
$$

We need that the sign $s_0$ restricts to quadratics on each four-bit frequency block, with common polar part. We prove this using the other slice. Let $K=H\operatorname{diag}((-1)^Q)H/1024$ and $z=H(b-\sigma_1)/8=s_1+4h_1$. Since $b-\sigma_1$ vanishes where $Q=1$, we have $Kz=z$. The matrix $K$ acts separately on each four-bit frequency block with entries $(-1)^{Q(i+j)}/4$. Also
$$
 \langle s_1,Ks_1\rangle=\sum(-1)^Q b^2=1024-2\cdot384=256.
$$

The four-bit block test in the [earlier second-transform argument](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/b1codes/residue.md) gives a contribution of 4 or 16 from each block. Indeed $K$ on one block is the normalized four-bit Walsh matrix up to signed permutations, $z$ and $Kz$ have entries $\pm1,\pm5$, and $s_1$ is their sign. The exact enumeration is reproduced in the companion script `block.py` using $Kz=z$ directly. Its six homogeneous conditions are vanishing Walsh coefficients on $Q=1$. Matching the two halves of length eight on those six sums gives 512 solutions of contribution 4 and 19600 of contribution 16. Thus all 64 blocks contribute four. No block has zero marked sites, since then $Ks_1=s_1$ there. As the total is 64, each block has one marked site $j$. The equation at $j$ has left side of magnitude five and the sum of the absolute contributions to the right side is $(15+5)/4=5$. All terms align, so
$$
 s_1(i)=s_1(j)(-1)^{Q(i+j)}
$$
within the block. This sign has quadratic phase. Because the full phase is cubic, the difference of the phases of $s_0,s_1$ is quadratic. Hence on a four-bit block $s_0$ has degree at most two and its polar form is independent of the six other bits.

## Excluding both possible polar ranks

For fixed six-bit frequency $y$ denote the block of $s_0$ by $g_y$, with $k_y$ marked sites. For each $u$ put
$$
 L_u(y)=\widehat{g_y}(u).
$$
Here the transform uses four bits. For $Q(u)=1$ the four-bit transform of the $P_0$ block vanishes, by $\sigma_0=0$ there and inversion on the remaining bits. Thus
$$
 3L_u(y)=4\widehat{h_0(\cdot,y)}(u),\qquad Q(u)=1 .
$$
There is a block with $k_y\le3$ since $\sum k_y=192$. If the common rank were four, all six $L_u$ in this equation would have magnitude four. Then $k_y=3$ and the three signed characters from the three marked sites would agree at all six positions. Those positions would lie in an affine plane, impossible. Otherwise the nonzero magnitudes are at least eight, so on this block the spectral support must be contained in $Q=0$.

If the common rank is two, the supports are parallel planes of four points, one of which lies in $Q=0$. Its direction is totally isotropic and equals its own orthogonal complement for the polar form of $Q$. Translating the plane outside itself adds a nonconstant affine bit to the restriction of $Q$, so each of the other three planes meets $Q=1$ in two points. Let $d$ count the blocks having these latter supports. Squaring and using Parseval in the six bits yields
$$
 \sum_{Q(u)=1,v}a(u,v)^2
 =\tfrac14\sum_{Q(u)=1,y}L_u(y)^2
 =32d.
$$
Hence $d\le24$. But the map assigning a plane to $y$ is a pair of quadratic bits, since the linear coefficients of the four-bit phase are quadratic in $y$. Each plane must occur since $a$ is odd everywhere. A fibre has size one fourth of the sum of 64 and the three signed character sums of the map. Each sum has magnitude at most 32, by the quadratic rank formula and the vanishing sum for a nonconstant affine bit. A fibre of size $64-d\ge40$ therefore forces all three signed sums to be 32, with $d=24$. After labelling this fibre by zero, all three nonzero linear combinations of the map have weight 16, supported on affine four-flats. The two component supports intersect in eight points, hence in an affine three-flat.

Each nonzero fibre is now an affine three-flat, being that intersection or its complement inside a four-flat. Fix $u$ in a plane corresponding to a nonzero fibre. The function $a(u,\cdot)$ is the six-bit transform of the signed indicator $L_u/8$ of that fibre, divided by two. Its residue sign modulo four is affine. Indeed the coefficient of any frequency monomial of degree two in $a(u,\cdot)$ is twice the signed sum over points of the three-flat fixing the corresponding two bits to one, hence is divisible by four. Coefficients of degree at least three are likewise divisible by four by character expansion. Thus the bit $(1-a(u,\cdot))/2\bmod2$ is affine. Since $a(u,\cdot)\equiv A(u,\cdot)+2Q(u)\pmod4$, this makes $A(u,\cdot)$ affine, contradicting rank ten since a six-space cannot be totally isotropic for the polar form of a nonsingular ten-bit quadratic.

If the common rank is zero, each $g_y$ is a signed character. For each $u$ with $Q(u)=1$ let $n_u$ count the blocks with character $u$. Then $64\sum_{Q(u)=1}n_u\le768$, so the six positive odd integers $n_u$ total at most twelve. They are odd because $a(u,\cdot)$ is the Walsh transform of $L_u/16$, a ternary vector supported on these $n_u$ positions. Thus one $n_u=1$. On this row $a$ is an affine sign. Since $a\equiv A+2Q\bmod4$, the restriction $A(u,\cdot)$ is affine too. This contradicts rank ten, since a six-space cannot be totally isotropic in a symplectic ten-space.

## The lower ranks and a correlation identity

There are additional restrictions at ranks six and eight. Let $D$ now be the $k$-flat supporting $HA$ for $k=6,8$, and let $\alpha$ denote the sign of $HA$ there. At rank eight, at most 64 sites on $D$ have $s=\alpha$. If the number is less than 64 then it belongs to $\{0,32,48,56\}$ by the Kasami–Tokura classification below twice minimum for $RM(3,8)$, applied to the agreement indicator. At rank six there are no agreements.

If the rank is six, or if the rank is eight with exactly 64 agreements, then
$$
 \mathbb E y=-1/2,\qquad \mathbb E X=0.
$$
Both secant bounds become equalities. Pointwise this forces
$$
 (X,y)\in\{(-1,-3),(1,1),(1,5)\}
$$
with respective counts $1024,768,256$ by the means. In particular $F$ is the sign of $S$ everywhere. Since $\mathbb E X=0$, summing $P\alpha$ over $D$ gives zero. At rank six this forces exactly 48 marked sites in $D$. At rank eight the marked sites of disagreement outnumber those of agreement in $D$ by 96.

Let $C(d)=\sum_a s(a)s(a+d)$, and extend $\alpha$ by zero off $D$. Then for $d\ne0$,
$$
 C(d)=2^{7-k/2}\sum_a h(a)\alpha(a+d).
$$
To prove this, use $y^2=6y+11-16X$ on the three pairs above, and $Hh=12r-32F$ by inversion of $HF=16(3s-4h)$. Thus
$$
 S^2=256r^2=256(11+A\,Hh/2).
$$
Taking the normalized transform at $d\ne0$ gives the claimed identity since $HA=2^{11-k/2}\alpha$. For each $d$, the phase of the product defining $C(d)$ is quadratic and invariant under translation by $d$. Thus $C(d)$ is either zero or a signed power of two divisible by 64. Consequently on each coset of the direction of $D$ other than $D$ itself, the number of marked sites is even and their binary vector sum vanishes. Indeed varying $d$ with $D+d$ fixed multiplies the summands by all characters on that coset up to an overall sign, by nonsingularity of the dual quadratic on $D$. The displayed sums are all divisible by four, so the signed sums over either half of every affine cut are even.

At rank six the 16-point set of unmarked positions in $D$ has every nonconstant character sum in $\{0,\pm4,\pm8,\pm16\}$. For $d$ in the direction of $D$, the right side reduces up to sign and the factor 16 to the character sum of its marked positions, since $s=-\alpha$ on $D$. Taking complements gives the assertion.

These restrictions leave both the cubic and quartic cases open.
