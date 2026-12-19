# Excluding rank four on an extremal hyperplane

**Theorem.** Suppose an eleven-bit Boolean sign has Walsh peak at most 48 and its Walsh transform $W$ is everywhere divisible by 16. On an affine ten-flat of frequencies where $P=W/16$ is odd, write
$$
 P=3s-4h,\qquad h=st,\qquad t=[|P|=1]
$$
with $s$ a sign. If $\widehat s$ is divisible by 16, there are at least **36** small coefficients on this flat.

We use the preliminary hyperplane bound, rank-two and rank-six exclusions, and the nine-flat bound of the earlier RM11 draft. They leave only $m=\sum t=32$ with $r=\widehat s/16$ of parity $Q$ a rank-four quadratic of weight 384. The argument below eliminates this case. Two finite steps are verified by the supplied Python script using integer arithmetic.

## Four-bit blocks

In the ten-dimensional coordinates on the flat use the unnormalized Walsh transform. Let $\widehat\sigma=8P$ so $\sigma$ takes values in $\{0,\pm1\}$. Put $\delta=r-2\sigma$ and $z=s+4h$. Then
$$
 \widehat\delta=16z,\quad \widehat h=4(3\delta-2\sigma),\qquad
 \sum\delta^2=448,\quad \sum\sigma^2=560.
$$
Use coordinates $(b,u)$ on the $\delta$ side and $(a,y)$ on the $s$ side, with $a,b$ on four bits and $u,y$ on six. By an affine coordinate change on $(b,u)$ take $Q(b)=b_1b_2+b_3b_4$. This only permutes and modulates the original frequency data. Write $O$ and $N$ for the sets of four-bit points where $Q$ is zero and one, of sizes ten and six.

Fix $y$ and let $Z,B,U,V$ denote the four-bit transforms of the restrictions of $z,h,t,P$ respectively. Thus $V=3Z-16B$. Writing $H_6$ for the six-bit transform, we have
$$
 Z(b)=(H_6\delta_b)(y),\qquad V(b)=2(H_6\sigma_b)(y),
 \qquad \delta_b(u)=\delta(b,u).
$$
Indeed these follow by taking the four-bit transform again in the displayed identities and using its square $16I$. We suppress $y$ in expressions for one block. The 64 blocks together satisfy
$$
 \sum_y\sum_{b\in O} Z(b)^2\le4096,\qquad
 \sum_y\sum_{b\in O} V(b)^2\ge45056.
$$
In fact on $N$ the vector $\delta$ is odd and $\sigma^2\le1$, leaving at most $448-384=64$ units of the first energy on $O$ and at least $560-384=176$ of the second. Apply Parseval with factors 64 and 256.

All $Z(b)$ are even, and their residue modulo four is constant within each block since $z$ is odd everywhere. For any fixed $b\in O$ the residue across blocks is constant too since $\delta_b$ is even. We split according to this common residue.

## Residue zero

Here every block sign $s$ has an even number of negative entries. Write $k=U(0)$ for the number of marked points in this block. We use the inequality
$$
 G=\sum_{b\in O}(V(b)^2-9Z(b)^2)\le256k.
$$
For $k=0$ it is immediate. For $k\ge7$ the Cauchy–Schwarz estimate from the earlier 16-point inequality gives
$$
 G/k\le 8\left(\sqrt{224^2+96^2(16-k)/k}-224\right)<256.
$$
For completeness, if $K$ is the Gram matrix of the ten Walsh rows in $O$ and $E=h^tKh$, expansion gives $G=-96s^tKh-128E$. On the support of $h$, the inner product contributes $E$ and the squared norm of $Kh$ is at least $E^2/k$. Since $K^2=16K$, the complementary norm is at most $\sqrt{16E-E^2/k}$. Thus $G/k$ is at most $96\sqrt{(16-k)(16x-x^2)/k}-224x$ with $x=E/k$. Completing the square gives the bound.

For $1\le k\le6$ the exact maxima follow by enumerating the signed supports $h$ up to translating one marked point to the origin and making its sign positive. Both transformations preserve $G$ and parity. At fixed $h$, minimize $s^tKh$ off the support by choosing the opposite sign to $Kh$ there. If needed, change one sign at minimum absolute cost to restore even parity.

| $k$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---:|---:|---:|---:|---:|---:|---:|
| Maximum $G$ | 256 | $-512$ | 0 | 1024 | 256 | 0 |

At equality with $k=1$ the six odd entries of $Z/4$ on $O$ each have magnitude one. At equality with $k=4$, $Z$ is divisible by eight, and on $N$ the pairs $(|Z|,|B|)$ consist of three $(24,4)$ and three $(0,0)$. The checker verifies these assertions for every maximizing sign, including all ties for the parity adjustment. In the two equality cases no coordinate of $Kh$ outside the support vanishes.

Summing gives
$$
 8192=45056-9\cdot4096\le\sum_y G\le256\cdot32=8192.
$$
All bounds are attained. In particular $\delta_b$ and $\sigma_b$ are signs for every $b\in N$. Within each block $Z/4\bmod2$ is affine in $b$. Indeed in the integer character expansion the degree-two coefficients of $Z$ are divisible by eight, being four times a sum of four odd numbers, and all higher coefficients are divisible by eight. On $N$ this affine bit is independent of $y$, since $H_6\sigma_b=3Z/2-8B$ is constant modulo four there as the transform of a sign. The six points in $N$ span affinely, as can also be seen from the nonconstant character sums of magnitude two of this quadratic support. Thus the affine bit is the same on every block. Any $k=1$ block would force at least $64\cdot6\cdot16=6144$ units of $Z$ energy on $O$, a contradiction.

Exactly eight blocks therefore have $k=4$ and all others have $k=0$. For some $b\in N$, the transform $B(b)$ is nonzero in at most four blocks by averaging. The sign pair $\delta_b,\sigma_b$ satisfies
$$
 H_6(3\delta_b-2\sigma_b)=16B(b).
$$
The right side has at most four nonzero entries of magnitude 64, so inversion gives $|3\delta_b-2\sigma_b|\le4$. The signs must agree. Then $H_6\delta_b=16B(b)$ is impossible, since on the eight nonempty blocks the nonzero $Z(b)$ have magnitude 24, and a zero transform everywhere cannot come from a sign.

## Residue two and normalization

On $O$ write $d_b=\delta_b/2$, so $H_6d_b=Z(b)/2$ is odd. Set $e_b=\sum_u d_b(u)^2$. Each $e_b$ is an odd positive integer and $\sum_{b\in O}e_b\le16$.

We may arrange $Z(b)\equiv2\pmod8$ for all $b,y$. To see this, the sign representing $Z(b)/2$ modulo four has affine bit in $b$ for each $y$ by the integer expansion just used. On $O$ its bit is affine in $y$ for each $b$ since the nonconstant coefficients of $H_6d_b$ have factors $2^j$ at degree $j$. Because $O$ spans, the bit is of the form
$$
 c+\ell\cdot y+b\cdot(v+Ay).
$$
Translate $a$ within each block by $v+Ay$ and multiply the block signs by $(-1)^{c+\ell\cdot y}$. This affine permutation and modulation normalize $Z$ as claimed, and on the other side only permute and change signs within rows $b$, preserving parity $Q$ and energies.

Put $r_b=d_b(0)$. For $e_b=1$ the normalization gives $d_b$ equal to the unit mass at zero, so $r_b=1$. For $e_b=3$ the three signed sites sum to zero as binary vectors by the constant residue of $H_6d_b$ modulo four. Hence none is zero and $r_b=0$. For $e_b=5,7$ take all $-2\le r_b\le2$. At most one such row can occur. For every block
$$
 |Z(b)/2-r_b|\le e_b-r_b^2\qquad(b\in O)
$$
since the absolute sum off zero is bounded by the squared sum there.

## The finite certificate

Use binary indices with bit one least significant. Up to affine permutations preserving $Q$, the at most three rows with $e_b>1$ lie in $(0,1,2)$ or $(0,1,4)$. Indeed the checker constructs affine permutations preserving $Q$ and verifies that the ordered pairs and the ordered triples from these representatives cover all possibilities. Such a change of $b$ permutes Walsh rows, preserves the normalization, and acts by signed permutations on each block. In descending order the nonzero values of $(e_b-1)/2$ are empty, $1,2,3$, $(2,1)$, $(1,1)$ or $(1,1,1)$. Only the last needs both representatives.

For each choice of these data the script lists every possible block. All seven rows of $O$ outside the designated triple must have $Z(b)=2$. The sixteen entries of $z$ lie in $\{-5,-1,1,5\}$. Enumerate the $4^8$ options for each half, matching their partial Walsh sums to two on those seven rows. The last input bit multiplies the second half's contribution by its character. Retain blocks satisfying the normalization and the individual bounds on $Z$. The entries of $z$ determine $h,t,P$ uniquely.

The following necessary conditions are used to exclude all sums of 64 retained blocks. Each sum here runs over the 64 blocks, with $b$ held fixed.
$$
\begin{aligned}
 \sum_y k &=32, & \sum_y V(b)^2 &\le16384,\\
 \sum_y Z(b)^2 &=256e_b, &\sum_y Z(b)&=128r_b \qquad (b\in O),\\
 24r_b-8 &\le \sum_y B(b)\le24r_b+8 &&(b\in O).
\end{aligned}
$$
The first two lines follow from Parseval and inversion. The last follows from $\widehat h(b,0)=12\delta(b,0)-8\sigma(b,0)$.

For some four-bit vector $\lambda$ we also have, for $j\ne0$,
$$
 \sum_y U(j)\le16-4[Q(j)+j\cdot\lambda=1],\qquad
 \sum_y\sum_{j\in N} U(j)\le88 ,
$$
with the bracket computed in the binary field. Indeed the cut $j\cdot a=1$ contains at least eight marked sites by the nine-flat bound. Their signed sum is $(\widehat h(0,0)-\widehat h(j,0))/2\equiv 2Q(j)\pmod4$. Hence the unsigned count is congruent to $2(Q(j)+j\cdot\lambda)$ modulo four, where $\lambda$ sums the four-bit locations of negative marks over the binary field. At least two $j\in N$ have $j\cdot\lambda=0$, again by the quadratic character sums. This proves both bounds.

For an inequality $\sum_y f\le C$ form the block score $64f-C$. Any nonnegative integer combination of these scores has nonpositive total for a feasible solution. The supplied file with separating vectors gives combinations that are strictly positive on every retained block. The smallest certified positive margin across all profiles and choices of $\lambda$ is 64. This is the contradiction in the second residue case.

## Reproduction

Run `python3 -B check_rank4.py` with `dual.json` alongside. The output is recorded in `checked.txt`. Only the Python standard library is used. Linear programming was used to find the multipliers, but checking them requires only integer operations.

Each entry in the certificate is indexed by the mask of the designated triple in the sorted list $O$, the three digits $(e_b-1)/2$, and the value $r_b$ for the row with $e_b\ge5$ (zero when absent). The checker tests every $\lambda$ and uses the best of the supplied vectors for that profile. The keys k, tq and p2q refer respectively to the count bound, the sum of $U$ over $N$, and the sum of $V^2$ over $N$. Key h1 uses the lower bound on $B$ summed over rows with $e_b=1$. The indexed keys z2, z, p2 and h sum the corresponding upper bounds for $Z^2,Z,V^2,B$ over rows of the specified energy. A minus on z2 uses the reversed equality. A key t followed by an index uses the corresponding bound on $U$.
