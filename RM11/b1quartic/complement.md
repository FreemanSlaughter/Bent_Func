# The 136-point example cannot be paired with its complement

Keep the notation of the nine-bit endpoint example in the two-space note. Inside its eight-dimensional supporting hyperplane, there is **no** signing of the other 120 points whose transform has magnitudes four and twelve. This argument tests a particular pairing only. It allows no conclusion about partitions into four blocks in general.

Use the eight-bit coordinates $(r,x)$ of that hyperplane and the dual coordinates $(a,y)$. Put $B=\{r:Q(r)=0\}$. The putative complementary sign $v$ is zero off $B\times\mathbb F_2^4$. For $r\in B$ the row $v(r,\cdot)$ has 12 entries of magnitude one and four zeros forming an affine plane. The direction of that plane is the annihilator of the radical $D_r$ of $h+r\cdot\pi$, by the quadratic Walsh formula. Write $K_r(y)$ for the four-bit Walsh transform of that row.

Suppose $\widehat v=4s'(3-4t')$ with $s'$ a sign and $t'$ the indicator of the entries of magnitude four. Its weight is 48 by Parseval. The cubic bit of $s'$ has the same cubic part as the phase $Q(a+\pi(y))+h(y)$ of the original example. Indeed the bit is $(\widehat v+4)/8\bmod2$, with a cubic coefficient equal to the parity of the support where the corresponding three input bits are one. The two complementary supports have identical such parities. Since $Q(\pi(y))=0$, we can write
$$
 s'(a,y)=(-1)^{Q'(a)+a\cdot L(y)+g(y)},\qquad L(y)=J\pi(y)+Ay+c
$$
where $Q'$ is a homogeneous quadratic in four bits (possibly zero), $J$ interchanges bits one and two and bits three and four, and $A$ is a binary matrix.

For fixed $y$ put $m_y=\sum_a t'(a,y)$ and $S_y=\widehat{s'(\cdot,y)}$. Then
$$
 K_r(y)=\tfrac34 S_y(r)-\sum_{a:t'(a,y)=1}s'(a,y)(-1)^{r\cdot a}.
$$

**Rank four.** Every $S_y$ has magnitude four everywhere. At each of the six points outside $B$ the first term has magnitude three and must cancel. Thus $m_y\ge3$ for every $y$, so all equal three. The three characters in the second term must agree up to signs everywhere outside $B$. This would put that six-set in an affine plane, impossible.

**Rank two.** The support of $S_y$ is a plane with fixed direction, with magnitude eight. When it meets the complement of $B$ we need $m_y\ge6$. Otherwise the plane is contained in $B$. For a given direction there is at most one such plane. Indeed its direction is totally isotropic for the polar form of $Q$, and the difference of two possible origins is orthogonal to that direction, hence lies in it. Let $d$ count the planes contained in $B$, with multiplicity. Then $d\ge8$ since $\sum_y m_y=48$.

For each of these $d$ values of $y$, take the dot product of $K(y)$ with $S_y/8$ on that fixed plane. The result is $24-2m_y$ by Walsh inversion. Hence its squared norm there is at least $(12-m_y)^2$. Summing, using $\sum m_y=48$, gives at least $d(6+48/d)^2\ge1152$ by Cauchy–Schwarz. The four rows have total energy $4\cdot16\cdot12=768$, a contradiction.

**Rank zero.** Now $K_{L(y)}(y)=(-1)^{g(y)}(12-m_y)$. All $K_r(y)$ are divisible by four. Indeed the transform of the correction set in the displayed formula is constant modulo two and must vanish modulo four outside $B$. Once it is even, its half modulo two is affine in $r$. It vanishes outside $B$, a six-set spanning all four dimensions because it is the support of a nondegenerate quadratic sign bit. Equivalently its nonzero character sums have magnitude two, by the quadratic transform formula.

For any $r\in B$, the integers $K_r(y)/4$ have squared sum 12. The pattern of three entries of magnitude two and all others zero is impossible because inversion would give a sum of three signs, which could never vanish. Hence the total excess of their magnitudes over one, counting only positive excess, is at most two. For $k$ preimages of $r$ under $L$ this gives
$$
 \sum_{y:L(y)=r}m_y\ge12k-4(k+2)=8(k-1).
$$
For $r$ outside $B$ the cost is $12k$. The total 48 therefore forces $L$ to map onto $B$, with no value outside $B$, and equality on each nonempty fibre.

For every singleton preimage $y$, we have $m_y=0$ and $K_{L(y)}(y)=\pm12$, with all other rows zero at $y$. The row is a signed character on the complement of its zero plane. Its three other nonzero coefficients, at $y+(D_{L(y)}\setminus\{0\})$, have magnitude four. None of those can occur at another singleton. At any nonsingleton $i$, the energy outside its assigned row is
$$
 \sum_{r\ne L(i)}K_r(i)^2=144-8m_i-(12-m_i)^2\le64
$$
by Parseval in $a$. Thus at most four singleton rows can require a nonzero entry there.

The accompanying standard-library script `complement.py` enumerates $10^5$ possible maps $L$ by specifying their values at zero and the four coordinate vectors in $B$. The prescribed quadratic part fixes the rest. Exactly 1,024 map onto $B$. Of these, 160 pass the singleton noncollision test, and none pass the four-row test. This finishes the exclusion.
