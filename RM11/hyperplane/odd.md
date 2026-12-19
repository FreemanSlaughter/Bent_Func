# The missing hyperplane case with 28 small coefficients

**Hyperplane theorem.** Let $W$ be the Walsh transform of an eleven-variable Boolean sign, with $16\mid W$ and $|W|\le48$. Every affine ten-dimensional hyperplane in frequency space on which the magnitudes lie in $\{16,48\}$ has at least **32** coefficients of magnitude 16. We use the preliminary estimate in the previous section and rule out its endpoint.

On the hyperplane write $P=W/16=s(3-4t)$ with $s$ a sign, $t=[|P|=1]$ of weight $m$, and $\widehat\sigma=8P$, where $\sigma$ is the half-sum of the input signs in corresponding pairs. Assume $\widehat s=8r$ with $r$ odd everywhere, since the other residue class at $m=28$ was excluded in the earlier note. Put $\delta=r-6\sigma$. We recall
$$
 \sum\sigma^2=576-m/2,\qquad \sum r\sigma=3072-4m,\qquad \sum\delta^2=256+30m.
$$
Thus at $m=28$ the support size of $\sigma$ is 562, $\sum\delta\sigma=-412$, and $\sum(\delta^2-1)/8=9$. At most nine positions are exceptional, meaning $|\delta|>1$.

## An auxiliary quadratic

Set $h=st$ and $w=\widehat h/2$. Walsh inversion gives
$$
 w=3r-16\sigma=3\delta+2\sigma.
$$
In particular $w$ is odd. Write $\chi=(-1)^q$ for the unique sign congruent to $w$ modulo four. Then $q$ has degree at most two. Indeed $w$ has integer multilinear coefficients, even in positive degrees since it is odd everywhere, and divisible by $2^{j-1}$ at degree $j\ge1$ by the character expansion. Therefore $(1-w)/2$ has degree at most two modulo two.

At ordinary points $\chi=(2\sigma^2-1)\delta$. At exceptional points, replacing $\delta$ by its representative $\pm1$ modulo four changes it by at most $4(\delta^2-1)/8$. The identity for $\chi$ holds for that representative. Hence
$$
 \left|\sum\chi\sigma+412\right|\le36,\qquad
 \left|\sum\chi\delta-100\right|\le36.
$$
For the second bound, use $\chi\delta=(2\sigma^2-1)$ at ordinary points and compare with the same representative elsewhere. Thus $\sum\chi r\le136-6(412-36)=-2120$. A quadratic of polar rank $2a$ has Walsh absolute sum $1024\cdot2^a$, by the usual decomposition into hyperbolic pairs. Since $r=\widehat s/8$, this forces $a=5$.

## An indicator carried by the exceptional points

Use linear coordinates in which the quadratic part of $q$ is $\sum_{i=1}^5 p_i$ with $p_i=x_{2i-1}x_{2i}$. The character expansion for $w$ remains valid in these coordinates. Put
$$
 \alpha=(1-\chi w)/4,\qquad E=1+\sigma+\binom{\alpha+1}{2}\pmod2.
$$
The integer $\alpha$ is well defined. At ordinary points the only possible values of $\chi w$ are $1,-3,5$. Since $\sigma\equiv-w\pmod3$ and $\sigma\in\{0,\pm1\}$, these give respectively $\sigma^2=1,0,1$ and $\alpha=0,1,-1$. Thus $E$ vanishes at each ordinary point.

We calculate the top binary coefficients of $E$.

1. The parity of $\sigma$ has degree at most six. Indeed $\sigma=\widehat P/128$ and the character-expansion coefficients at every degree $j\ge8$ vanish modulo two after division. At degree seven the residual sum is even because it has eight odd summands.
2. The degree-$j$ coefficients of $\chi$ and $w$ are divisible by $2^{\lceil j/2\rceil}$. For $\chi$ expand its quadratic sign into factors $1-2p_i$ and affine sign factors. For $w$ use the divisibilities above. Products retain the bound. Thus $\alpha$ modulo four has degree at most six, and modulo two has degree at most four. Its degree-four part modulo two is
$$
 \sum_{i<j}p_i p_j.
$$
Indeed at order four in $\chi w$ modulo eight the contribution from $\chi$ alone is four times this sum up to sign. The order-four coefficients of $w$ are divisible by eight. Products of two disjoint quadratic terms contribute zero in total modulo eight because $w\equiv\chi\pmod4$ and the two orders cancel. All remaining contributions are multiples of eight.
3. To expand $\binom{\alpha+1}{2}$ use $\binom{u+v}{2}=\binom u2+\binom v2+uv$ on the integer multilinear monomials. A single monomial contributes degree at most six by the modulo-four bound. Cross terms use only odd coefficients of $\alpha$ and thus have degree at most eight. Their degree-eight part is
$$
 \sum_{i<j<k<l} p_i p_j p_k p_l,
$$
since each four-set has three unordered partitions into two pairs.

Consequently $E$ has degree eight with the displayed top part. Its support has even size and zero first binary moments. Its second binary moment matrix has five hyperbolic pairs and rank ten. This follows by summing $E$, $x_i E$ and $x_i x_j E$ over the cube, where only the full monomial survives. The ten coordinate evaluation rows on the support are therefore independent and span a nondegenerate space for the binary dot product. Their orthogonal complement contains the nonzero isotropic all-ones row, so has dimension at least two. The support must have size at least twelve, contrary to the upper bound nine.

## Additional restrictions at 32 in the odd case

We continue with $m=32$ and $r$ odd. The auxiliary sign $\chi$ must still have full polar rank ten. To prove this, put $y=\chi w$, $u=\chi\sigma$, $v=\chi\delta$. Then $|y|\le16$ by the support size of $h$, $y\equiv1\pmod4$, $u\equiv-y\pmod3$, $v=(y-2u)/3$ and $\chi r=v+6u$. Write $k_y$ for the count of each possible $y$.

| $y$ | $u$ | $v$ | $\chi r$ | $(v^2-1)/8$ | $E$ |
|---:|---:|---:|---:|---:|---:|
| 1 | $-1$ | 1 | $-5$ | 0 | 0 |
| $-3$ | 0 | $-1$ | $-1$ | 0 | 0 |
| 5 | 1 | 1 | 7 | 0 | 0 |
| $-7$ | 1 | $-3$ | 3 | 1 | 1 |
| 9 | 0 | 3 | 3 | 1 | 0 |
| $-11$ | $-1$ | $-3$ | $-9$ | 1 | 0 |
| 13 | $-1$ | 5 | $-1$ | 3 | 1 |
| $-15$ | 0 | $-5$ | $-5$ | 3 | 1 |

Now $\sum u^2=560$, $\sum uv=-416$ and $\sum(v^2-1)/8=24$. Put
$$
 L=k_{13}+k_{-7}-2k_{-11}-k_{-15},\qquad B=k_{-11}+k_{-15}.
$$
Then $L+3B\le24$ by the table. Also
$$
 \sum u=-416+4(L+B),\quad
 \sum\chi r=-2304+16L,\quad
 \sum y=-256-16L-64B.
$$
For example the first identity follows by summing $u-uv$. For the second, sum $v-(2u^2-1)$ and combine with the first identity and the budget 24. The last follows from $w=3r-16\sigma$.

Since $\sum\chi r\le-1920$, the rank is at least eight. Suppose rank eight. By affine changes, assume $\widehat\chi$ is supported on the subspace $A$ of the first eight variables, with value $64\chi^*$ there for an eight-bit quadratic sign $\chi^*$. Here translating the support amounts to multiplying $\chi,r,\sigma,w$ by the same character and translating $s,h,P$ on the other side. All the preceding identities are unchanged. Then
$$
 \sum\chi r=8\sum_A s\chi^*.
$$
Thus $s$ disagrees with $-\chi^*$ on at most eight points of $A$. Since both have degree at most four, the minimum nonzero distance is 16. Hence $s|_A=-\chi^*$, $\sum\chi r=-2048$, $L=16$ and $B\le2$. Using $w=\widehat h/2$ gives
$$
 -512-64B=\sum y=32\sum_A \chi^* h,
$$
so $A$ contains $16+2B$ sites of $h$.

Write $s_b,h_b$ for the restrictions to the other three cosets indexed by $b\in\mathbb F_2^2\setminus\{0\}$. All $s_b$ have degree at most three, since their pure quartic coefficients in the first eight variables agree with those of $s|_A$. Thus $V_b=\widehat s_b/8$ is integral. At any fixed first eight frequency coordinates, the four values of $\chi r$ sum to $-8$ by the known transform on $A$. Since $\chi$ is independent of the last two bits,
$$
 \chi V_b=(z_1+z_2+4)/2,
$$
where $z_1,z_2$ are the two values of $\chi r$ at last coordinates annihilating $b$. All four values are $-1\bmod4$, so $V_b$ is odd. If none is $-9$, each pair sum lies between $-10$ and $2$, using the complementary pair. Hence $|V_b|\le3$ except at most $B\le2$ places. Always $|V_b|\le7$ by the same argument with lower pair bound $-18$.

Put $H_b=\widehat h_b$. The identity $\widehat h=6r-32\sigma$ gives $H_b\equiv6V_b\pmod8$ by averaging over the four last coordinates with the appropriate character. Consequently $H_b/2$ is odd and congruent to $-V_b\pmod4$. Let $\theta_b$ be the sign congruent to $V_b\pmod4$. As above it is quadratic, with polar coefficients equal to the second binary moments of $\operatorname{supp}h_b$. For $|V_b|=1,3$ we have $\theta_b V_b=(3-V_b^2)/2$, whereas for $|V_b|=5,7$ the left side exceeds the right by 16. Parseval therefore gives
$$
 \sum\theta_b V_b\le(3\cdot256-1024)/2+2\cdot16=-96.
$$
Since $V_b=\widehat s_b/8$, the polar rank of $\theta_b$ is at least four. The support of $h_b$ has even size and zero first binary moments since $H_b$ is constant modulo four. The ten-row argument above, now using four independent coordinate combinations with nonsingular Gram matrix, gives at least six sites per coset. This requires at least $16+3\cdot6=34$ sites, contradicting $m=32$.

## A near-agreement constraint

At rank ten $\widehat\chi=32\chi^*$ for a bent sign $\chi^*$. With $p$ the number of sites in the support of $h$ where $s=\chi^*$,
$$
 -256-16L-64B=\sum y=16(-32+2p).
$$
Also the exceptional polynomial satisfies
$$
 12\le\operatorname{wt}(E)=L+2B=16-2p-2B,
$$
so $p+B\le2$. In particular $s$ must agree with $-\chi^*$ on at least 30 of the 32 marked sites. Their second-moment matrix is the nonsingular polar form of $\chi$, while the second-moment matrix of $E$ in dual coordinates is its inverse. In symplectic bases both statements follow directly from the coefficient formulas above.

In fact $p$ is even. In symplectic coordinates $\chi^*$ has the same paired quadratic part as $\chi$, as follows by summing over each pair. On the 32 marked sites the number of negative values of $\chi^*$ is odd. Indeed the marked sites have zero first binary moments (by the even linear coefficients of $w$), and each of the five paired monomials sums to one. The number of negative values of $s$ on these sites is also odd since $\widehat h(0)=2w(0)$ is two modulo four. Thus $p=0$ or $2$. At this stage the only possible triples are
$$
 (p,B,\operatorname{wt}(E))\in\{(0,0,16),(0,1,14),(0,2,12),(2,0,12)\}.
$$

These counts also fix the distance between the dual sign and $s$. Since $\sum\chi r=4\sum \chi^*s$, the number of agreements between $s$ and $\chi^*$ on the whole hyperplane is $224+2L$. In particular it is 256, 248, 240 or 248 respectively. We exclude the last two triples in the section on twelve exceptional points.
