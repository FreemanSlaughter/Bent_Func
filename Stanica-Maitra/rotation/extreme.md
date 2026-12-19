# Two exclusions on the opposite-pair slice

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Let the 14 coordinates consist of seven opposite pairs. The slice in question is the set of words having exactly one 1 in each pair. This is an affine seven-flat.

**Proposition.** For a homogeneous quartic rotation-symmetric bent function on 14 variables, the absolute sign sum on this slice belongs to $\{16,40,128\}$. The [diagonal theorem](../progress.pdf) separately rules out 128, since equality at one Walsh frequency would make the dual diagonal affine.

For the 24 projection cases with $D=2,3,7$, the restriction must in fact induce a bent function on the six-dimensional quotient by complementation. The full conjecture remains open.

## The diagonal of the dual

Index the coordinates as two seven-cycles of the rotation by two, matched by the half-turn. Write
$$
g_z(t)=f(t+z,t),\qquad m(z)=\sum_t(-1)^{g_z(t)}.
$$
Thus the slice in the proposition has $z=\mathbf 1$. For bent $f$ let $h(v)=f^*(v,v)$, where $f^*$ is its Walsh dual. Walsh inversion gives
$$
W_h(z)=m(z).
$$
Indeed the Walsh coefficient $W_f(v,v)$ is the Fourier transform of $m$ at $v$, and the dual normalization is $128$.

Both $f$ and its dual are invariant under simultaneous cyclic shifts and interchange of the layers. The degree of the dual is at most seven by the bent degree bound. On identifying the two layers, all pairs of distinct interchanged monomials cancel. A fixed monomial uses both or neither of each pair, so $h$ has degree at most three. Also $m(0)=0$ by the odd parity of $Q$ in [the projection argument](invariant14.md). On the diagonal only the fixed quartic monomials survive, forming a quadratic with even vertex degrees and an odd number of edges. Complementation changes its value by one.

Enumerate the $2^9$ cyclic functions of degree at most three with zero constant term. The possible absolute values at $127$ among the balanced functions are $16,40,72,96,128$. Only two of the balanced functions have $|W_h(\mathbf 1)|=96$. Up to an overall sign their spectra have $-96$ at $127$ and $32$ on the cyclic orbit of either $11$ or $13$, using seven-bit masks. All other values vanish. Thus in particular $m(1)=0$ and every $m(z)$ is divisible by 32.

For $|W_h(\mathbf 1)|=72$ only one normalized function qualifies. Its cubic terms have representatives $11$ and $13$. With $a=m(1)$ its spectrum is given by $|a|=8$ and
$$
m(z)=
\begin{cases}
9a & z=127,\\
-3a & z\text{ on either orbit of }11,13,\\
a & \text{otherwise if }\operatorname{wt}(z)\text{ is odd},\\
0 & \text{otherwise}.
\end{cases}
$$
Here $1$ as an integer denotes the single-bit word, while $127$ denotes $\mathbf 1$.

## Cubic terms of the diagonal

For a triple of pair labels $S$, let $T$ be the complementary four labels. The coefficient of $h$ on $S$ is the coefficient of the dual on the six coordinates of the three pairs in $S$. This follows by the cancellation under layer interchange. By the [sextic coefficient formula](dual14.md), it is the integer multilinear coefficient of the sign of $f$ on the eight coordinates over $T$, divided by four and reduced modulo two.

Expanding the sign function as a product over the selected quartic monomials shows that this is the parity of disjoint pairs of such monomials covering the eight coordinates. Layer interchange cancels all nonfixed pairs. A fixed pair is either a matching of two edges of $Q$ on $T$, or two interchanged monomials projecting to $T$. Thus the coefficient is $D_T$ plus the number of these matchings, reduced modulo two. Requiring the cubic orbits $11,13$ alone leaves four representatives $(Q,C,D)$ among the 72, namely $(1,18,15)$, $(1,26,15)$, $(7,2,21)$ and $(7,27,21)$.

## Two equation systems

Use the 72 representatives from [the projection calculation](cases.py). Ordering pairs by steps of two instead of steps of one acts on the projection by an allowed multiplier. Within each representative, eliminate first by descending degree in $t$, then impose the 13 projection bits. The resulting 60 free variables split into blocks $A,B,C$ of lengths 25, 30, 5. Changes in $B$ add functions affine in $t$, and changes in $C$ add functions independent of $t$. Here $C$ denotes a block of free variables, distinct from the fixed projection of triples. The script checks these properties and checks that the last two blocks leave $|m(127)|$ and $m(1)$ unchanged. The span of all free changes on the slice $z=127$ has just 16 elements. Enumerating these shows that 96 can occur only for the 24 representatives with $D=2,3,7$.

For those 24 representatives the only other possible magnitude is 16. The script checks each slice restriction with magnitude 16 at zero against every even-weight frequency. The Walsh coefficients all have magnitude 16 there. These are precisely twice the coefficients on the six-dimensional quotient by complementation, proving the additional assertion once 96 has been excluded.

For the 96 case at fixed $A$, the condition $32\mid m(z)$ is linear in $B$ and independent of $C$ for nonzero $z$. To see this, $g_z$ is invariant under translation by $z$ and has degree at most three because the degree-four part in $t$ vanishes on the diagonal. Work on the six-dimensional quotient by $z$. Adding affine functions amounts to taking Walsh coefficients there, up to sign. The original sum is twice the quotient Walsh coefficient. For a cubic $p$ on six variables write
$$
W_p(u)=\sum_y(-1)^{p(y)}\prod_i(1-2u_i y_i).
$$
Terms of degree at least two in $u$ vanish modulo 16. In degree two, the remaining sign sum is on four variables, hence divisible by four since a cubic there has even weight. In degree three the remaining sign sum is even. Each linear coefficient is divisible by eight by the same even-weight argument on five variables. The constant term is checked divisible by eight in the search. Thus $W_p/8$ modulo two is affine and insensitive to sign.

For the 72 case use $m(z)$ modulo 32 as prescribed by the displayed spectrum. After doubling, the variable part of $W_p$ is linear modulo 32 with coefficients divisible by 16. An affine constant change multiplies the sum by a sign. This leaves the variable part unchanged modulo 32 and adds a multiple of 16 to the constant part, since the original sum is a multiple of eight. Thus the prescribed residue gives an affine equation on the combined block $(B,C)$ once the residue modulo 16 has been checked. For the five representatives $z$ of weight three, the 35 columns span just four dimensions as functions of $t$. Test all 16 changes against the exact prescribed sum and impose every affine equation satisfied by the acceptable changes. This can only enlarge the local solution set.

A second system comes from the weights of $f$ on coordinate subspaces of dimensions $d\ge10$. Each such weight is divisible by eight. Indeed by Walsh inversion the sign sum is $2^{d-7}$ times a sum of $2^{14-d}$ signs and hence a multiple of 16. If the original independent basis functions are $f_i$, expanding the XOR over the integers shows that the coefficient for a product of $r$ distinct coefficient bits in the weight equals
$$
(-2)^{r-1}\operatorname{wt}(\prod_i f_i)
$$
on that subspace, with the product taken over the selected indices. Terms of degree four and higher vanish modulo eight. For $r=1,2$ the weight of the product is a multiple of $2^{3-r}$ by its degree bound (or the direct divisibility checks in the script). Divide by four and reduce modulo two to obtain a cubic system.

After imposing the projection, eliminate the coefficient vectors for cubic terms with at least two factors from $B,C$. Their rank is 40. The remaining quadratic terms in these blocks involve only $B$ and have rank 49. Retaining 32 of these equations gives
$$
K(A)+L(A)(B,C)+Q(B)=0,
$$
where $K,L$ have degrees at most three and two respectively, and $Q$ is quadratic with fixed coefficients.

## Exhaustion

For each of the 24 representatives in the 96 case the C++ routine visits every $A$ in binary reflected Gray order. It filters by $|m(127)|=96$ and $m(1)=0$, solves the linear conditions for $B$, then tests every solution against the 32 equations after projecting out the five $C$ columns. It enumerates all compatible $C$ on hits. The Python driver reevaluates the 32 equations and exact diagonal sums, then checks selected full Walsh coefficients for every candidate having the required support. Of 1,144,015,028,224 pairs $(A,B)$ tested, 8,762 triples survive the 32 equations, and 119 have the required support. None passes the Walsh tests.

The 72 case uses the four representatives identified by the cubic coefficients. It requires $|m(127)|=72$ and $|m(1)|=8$, then solves the affine constraints on $(B,C)$ jointly. The second C++ routine tests every solution against the 32 equations. Of the 127 surviving triples just one meets the exact prescribed spectrum. It fails a full Walsh coefficient test.

Reproduce from the directory containing the supplied cases.txt, using Python 3.10+ and a Linux x86-64 CPU with AVX-512BW. Keep assertions enabled.

```sh
g++ -std=c++20 -O3 -march=native extreme.cpp -o extreme
python3 extreme.py
g++ -std=c++20 -O3 -march=native seventy.cpp -o seventy
python3 extreme.py --72
```

In [the transcript](extreme.txt), gp, gw and gl count $A$ after the slice sum test, the zero at $1$, and linear consistency. The fields gf, gg and gchk count $(A,B)$ tested, matching the low 16 projected bits, and matching all 32 projected bits. The last three counts refer to triples $(A,B,C)$, first after the 32 equations, then after the support test, and finally after the Walsh tests.

In [the 72 transcript](seventy.txt) the second filter is $|m(1)|=8$. The counts gf, gg and gchk refer to triples $(A,B,C)$ directly, and support requires the entire prescribed spectrum. Here gf counts inputs to the SIMD filter and gg counts inputs to the 32-bit test. Spaces of dimension below five pass directly to the latter test.
