# Autocorrelation away from the common subspace

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

We use the notation of the [six-input quotient argument](six.md) and [cubic case](cubic.md), namely $V=\mathbb F_2^6$, $P:V\to\mathbb F_2^4$, $k_h=W_{hP}/8$, $S_h=k_h\bmod2$, $D_h=A_h/16$ where $A_h$ is the autocorrelation. Put $J_h=\sum k_h^4$. If the nonzero components have $|k_h|\le3$, then

$$
\sum_{a\in V}D_h(a)^2=J_h/4,\qquad
\sum_{h\ne0}D_h(a)^2\ge16\quad(a\ne0).
$$

The first follows by Parseval. For the second, the sum equals $(16\sum_w c_a(w)^2-64^2)/256$ using the counts $c_a(w)$ of $D_aP=w$. Each count is a multiple of eight. Equality requires eight nonempty fibers of size eight each.

**Theorem.** Under the hypotheses of the six-input quotient argument, $\operatorname{NL}(F)\le64$. Thus every potential counterexample in eight variables has at most one independent common linear structure in its bent complement.

Assume to the contrary that all $|k_h|\le3$ for nonzero masks. Let $s=\operatorname{wt}(S_h)$, $E_i=\{v:|k_h(v)|=i\}$, $t=|E_3|$, $e=|E_2|$, with the mask understood. Recall $s+4e+8t=64$ and $J_h=256+48t-3s$. When $e=2$ and $t$ odd, transforming $k_h^2=S_h+4\,1_{E_2}+8\,1_{E_3}$ at any frequency separating the two elements of $E_2$ contradicts divisibility of the transforms of $k_h^2$ and $S_h$ by 16.

## Three estimates

For a cubic or lower component, $J_h\le352$ by the cubic case, so the sum of $D_h^2$ off any subspace is at most $88-16=72$ since $D_h(0)=4$.

For a quartic with $0\notin L_h$, write $C=\langle L_h\rangle$, a linear three-space. Then $s=32$. If $t\le2$ then $J_h\le256$, leaving at most 48 off $C$. The case $t=3$ was excluded. If $t=4$, the entire support of $k_h$ equals the support of $S_h$, and $C=\langle L_h\rangle$. In coordinates dual to $C$ the latter support consists of four points times a free three-bit coordinate, by Fourier inversion of $S_h$. Each of the four cosets of $C^\perp$ in the support has eight entries of squared magnitude 1 or 9. Writing $m_i$ for the counts of magnitude three in these cosets, their total squared magnitudes are $8+8m_i$, with $\sum_i m_i=4$. Each $m_i$ is even. To see this, use coordinates $(p,q,r)$ on $C$ with $L_h$ the plane $r=1$. Its Fourier support description implies that the four points in the dual space form a graph $k=ij+\text{affine}(i,j)$, since the quadratic part of $S_h$ is $ij$ and toggling $k$ complements the bit. Take the three-variable Walsh transform of each eight-entry list on a coset of $C^\perp$. At a fixed argument, the four resulting values have two-variable Walsh transform of constant magnitude eight, both as given and after multiplication by the graph signs. This follows by full Walsh inversion at $r=0,1$. A four-entry list with that transform is either a single entry $\pm8$ and three zeros, or four entries $\pm4$ with negative sign product, as seen by inverting the four signs. The second option cannot hold for both lists since the graph signs have negative product. Thus each transformed list consists only of zeros and $\pm8$. Parseval gives $1+m_i$ nonzero entries, and inversion of the list shows that this count is odd because its original entries are odd. Also $hP$ is affine on every coset of $C$, since at each fixed complementary argument exactly one of the four values is nonzero.

Consequently orthogonality on $C$ gives
$$
\sum_{a\in C} D_h(a)^2
=\frac{8}{256}\sum_i (8+8m_i)^2\ge40.
$$
The minimum is attained with counts $2,2,0,0$. Thus at most $88-40=48$ remains off $C$ in every case of a quartic with $0\notin L_h$.

For a quartic with $0\in L_h$, put $U=L_h$ of dimension two. Then $s=16$ or 48, and in the former case $S_h$ is supported on one coset of $U^\perp$, by rank two and Fourier inversion. We claim the sum off $U$ is at most 60. For $s=48$ or $s=16,t\le1$ this follows from $J_h/4-16\le60$. For $s=16$ write $M_i$ for the sums of $k_h^2$ on the four cosets of $U^\perp$, starting with the odd coset. Then
$$
\sum_{a\in U}D_h(a)^2=\frac1{64}\sum_i M_i^2,
\quad M_1=16+8t,\quad \sum_{i=2}^4 M_i=48-8t.
$$
For $t=2,3,6$ this gives lower bounds $16,28,64$, respectively, by retaining the first term or using Cauchy on the rest. Subtracting from $J_h/4$ gives at most 60. The case $t=5$ is impossible since $e=2$.

For $t=4$, the four entries of magnitude two are in one outside coset. Indeed translate the frequencies so the odd coset is $U^\perp$. On a fixed spatial coset of $U$, the sum $\sum_v k_h(v)(-1)^{v\cdot x}$ is a constant plus four signed characters of magnitude two. It takes only the values $\pm8$. On at least one such coset it is nonconstant, as not all frequencies lie in $U^\perp$. To attain both signs there, the four terms must all attain their simultaneous extremes, so the constant is zero. After grouping characters the squared coefficients sum to 64 by Parseval, whereas the sum of absolute coefficients is at most eight. Thus only one character occurs and all four frequencies restrict identically to $U$. Now $\sum M_i^2=48^2+16^2$, giving a contribution 40 on $U$ and 60 outside. This completes the three estimates.

## All the planes lie in a linear three-space

Let $r$ be the rank of the quartic-part map. Rank zero is covered by the cubic case. Assume $r\ge1$ and all nonempty $L_h$ lie in a common linear three-space $C$. There are $2^{4-r}-1$ nonzero masks of degree at most three, called cubic masks below, even when their degree is smaller. Among the quartic masks, the number with $0\in L_h$ is zero or eight since the plane indicators are linear in $h$.

The sum over all nonzero masks and all directions outside $C$ must be at least $56\cdot16=896$. If no plane contains zero, the sum is at most $8\cdot48+7\cdot72=888$. If eight contain zero and $r\ge2$, the sum is at most $8\cdot60+4\cdot48+3\cdot72=888$. These are contradictions.

For $r=1$ with all eight quartic masks having the same linear plane $U$, instead sum outside $U$. The seven cubic masks form the nonzero part of a three-space, hence at most six of them are high by the second-digit argument in [the cubic case](cubic.md). This gives
$$
960=60\cdot16\le\sum_{a\notin U,h\ne0}D_h(a)^2
\le8\cdot60+6\cdot72+48=960.
$$
Equality requires six high cubic masks, and the last cubic mask must have $J_h=256$. The periods of the six high masks are outside $U$ since their entire contribution on $U$ is from zero. At each of those directions equality in the derivative bound forces the derivative distribution to be uniform on an affine hyperplane. Hence the six periods are distinct and the last cubic component has zero autocorrelation there. This is precisely the configuration excluded at the end of [the cubic case](cubic.md).

## The common affine three-space misses zero

The only remaining case has $r=2$ or $3$ and all nonempty $L_h$ contained in an affine three-flat missing zero. Its linear span $W$ has dimension four. Every quartic mask now has $s=32$. Call any mask high if $J_h=352$, which for these quartic masks or the cubic masks is equivalent to $s=32,t=4$. Each other nonzero mask gives $J_h\le256$. Since $\sum J_h\ge4992$ as in the cubic case, at least twelve masks are high.

For $r=2$ there are at least nine high quartic masks, and for $r=3$ there are at least eleven. These lie in $2^r-1$ nonzero cosets of the kernel of the quartic-part map. For $r=2$ some coset contains at least three high masks out of four. For $r=3$ some coset contains both masks. In either case their pairwise sums span the kernel, and the masks in this coset have a common plane $L_h$ by the linearity proved in the six-input argument.

Each of these high quartic components is affine on the cosets of the same linear three-space $C=\langle L_h\rangle\subset W$, by the graph argument above. This property is closed under addition, so all cubic masks have it. For every such mask $j$, $S_j$ is constant on cosets of $C^\perp$. Indeed summing the sign over the eight-point spatial cosets of $C$ in the Walsh transform, and dividing by eight, gives a signed sum over those cosets on which the slope matches the frequency restricted to $C$. Its parity depends only on that restriction.

For a high cubic mask, the odd hyperplane therefore has normal $p_j\in C$, so $D_j(0)^2+D_j(p_j)^2=32$. Its contribution outside $W$ is at most $88-32=56$. Every other cubic mask contributes at most 48 there. Each quartic contributes at most 48 by its own three-space estimate. We obtain the contradiction
$$
768=48\cdot16\le\sum_{a\notin W,h\ne0}D_h(a)^2\le12\cdot48+3\cdot56=744.
$$
This proves the theorem. $\square$

The argument leaves the cases of zero or one independent common linear structure in the eight-input bent complement open. This AI-assisted draft has not been peer reviewed. No priority claim is made.
