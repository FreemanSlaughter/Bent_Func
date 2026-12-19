# The complete neighborhood through distance 48

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

**Theorem.** For each of the direct sums from seeds A and B there are exactly **252** other optimal words within Hamming distance 48. Of these, 60 are at distance 32 and 192 at distance 48. All arise by the subspace replacements described in the preceding section. Here the allowed changes start anywhere among the 8192 coordinates. The conclusion is local to these two centers.

## An inequality on the large coefficients

Use the coordinate order of the switch construction. Let $F(x)=(-1)^{f(x)}$, $T(t)=(-1)^{[t=3]}$ and let hats denote unnormalized Walsh transforms. Put $W=\widehat F$, $B=\{a:|W(a)|=16\}$ and $P=\{a:|W(a)|=48\}$. These partition the eleven-bit frequencies, with $|B|=256$. Define $U$ to be the three-dimensional space of changes to $w$ alone, and $Z=U^\perp$ the 256 frequencies with zero $w$ component.

Let the changed inputs in layer $t$ be $D_t$, where $m_t=|D_t|$ and $\sum_t m_t\le48$. Put $h_t=\widehat{F1_{D_t}}$. Since $\widehat T=2T$, the changed transform at $(a,b)$ is
$$
 2W(a)T(b)-2\sum_t(-1)^{b\cdot t}T(t)h_t(a).
$$
For $a\in P$ the first term is already at the cap in magnitude. Therefore
$$
 R_b=\operatorname{sgn}(W(a))T(b)\sum_t(-1)^{b\cdot t}T(t)h_t(a)\ge0.
$$
Summing in $b$ gives $2\operatorname{sgn}(W(a))\sum_t h_t(a)$. Inversion gives $4|h_t(a)|\le\sum_b R_b$. Thus
$$
 2\max_t |h_t(a)|\le\operatorname{sgn}(W(a))\sum_t h_t(a),\qquad a\in P.
$$
Summing and exchanging transforms, and using the checked maximum of $F\widehat{W1_P}$ (2496 for A, 2688 for B), gives
$$
 \sum_{a\in P}\max_t |h_t(a)|
 \le\frac1{96}\sum_t\sum_{x\in D_t}F(x)\widehat{W1_P}(x)
 \le1344. \tag{1}
$$

Call the 256 frequencies with any fixed three-bit $w$ frequency $j$ a row, so $Z$ is row zero. Define $A_j=\operatorname{sgn}(W)1_{P\cap\text{row }j}$ and $A_*=\sum_{j\ne0}A_j$. Direct transformation gives
$$
 \|\widehat A_j\|_\infty\le34\ (j\ne0),\quad
 \|\widehat A_*\|_\infty\le54,\quad
 \max F\,\widehat{(3A_*+A_0)}\le156 .
$$
Thus (1) restricted to a single nonzero row is at most $34\cdot48/2=816$. Each nonzero row has 12 points of $B$. Also $\widehat{1_B}$ is 256 at zero, 160 on $U\setminus\{0\}$ and at most 32 in absolute value elsewhere. All these finite checks use only the two seeds.

## Low-weight polynomials

For $0\le r\le n$, a nonzero multilinear polynomial of degree at most $r$ on $n$ bits has weight at least $d=2^{n-r}$. Restriction to the variables of a highest-degree monomial has odd weight for every choice of the other coordinates. Moreover, weight less than $3d/2$ forces the support to be an affine $(n-r)$-flat. To see this, the case $r=0$ is immediate. Otherwise choose an affine flat of largest dimension missing the support. If its codimension is $k$, every other parallel coset meets the support by maximality. Its union with the empty flat has dimension $n-k+1$, so each such coset contains at least $d/2^{k-1}$ support points. The sum over $2^k-1$ cosets forces $k=1$. After an affine change the polynomial is $x_1$ times one of degree at most $r-1$ on $n-1$ bits. Induction completes the proof.

For each layer write $h=h_t$. If $2^j$ divides $h$ everywhere, then $h/2^j\bmod2$ has degree at most $j$. Indeed, expanding characters gives integer coefficients divisible by $2^i$ in degree $i$, and coefficients of the quotient are integral by finite differences.

We will also need that a degree-at-most-three polynomial on eleven bits of positive weight below 448 has support in a hyperplane. The empty-flat argument gives $k\le2$ since $d=256$. For $k=2$ use coordinates $(x,y)$ with $y$ two bits and with slice $y=0$ empty. Each of the other slices is at most quadratic on nine bits, of weight at least 128 and below 192. Each is thus a seven-flat. The three quadratic parts add to zero, since the sum over $y$ has degree at most one in $x$. The quadratic part of each flat indicator is the exterior product of its two independent normals, with polar rank two. The first two normal planes must meet in a line, since otherwise the polar rank of their sum would be four. They cannot coincide since the third quadratic part is nonzero. Writing the products as $a\wedge b$ and $a\wedge c$ shows the third is $a\wedge(b+c)$. Thus the linear form $a$ is constant on each of the three flats. Its three values extend to an affine function of $y$, giving the required hyperplane.

## Divisibility outside row zero

For a flat $a_0+N^\perp$ of codimension $k$ the number of points of $B$ on it is
$$
 2^{-k}\sum_{x\in N}(-1)^{a_0\cdot x}\widehat{1_B}(x).
$$
Suppose some $h$ is not everywhere divisible by eight. Take the largest common power $2^i$ dividing its values, $i\le2$. For $i\le1$ the weight bound on the nonzero parity gives a cost in (1) of at least $2^i(2048/2^i-256)\ge1536$. For $i=2$ the parity has weight at most $256+1344/4=592<768$, so its support is a nine-flat. It needs at least $512-1344/4=176$ points of $B$. Its normal plane must lie in $U$, since otherwise it has at most $(256+160+2\cdot32)/4=120$ such points. Thus it contains a whole nonzero row, costing $4(256-12)=976>816$ there. This proves $8\mid h$.

Now $d=h/8\bmod2$ has degree at most three and weight at most $256+1344/8=424<448$. If nonzero it is supported in a hyperplane, which contains at most $(256+160)/2=208$ points of $B$. Its weight is therefore at most $208+1344/8=376<384$, so it is an eight-flat indicator. If the normal space meets $U$ in dimension at most one, it has at most $(256+160+6\cdot32)/8=76$ points of $B$, costing $8(256-76)>1344$. Otherwise the eight-flat projects onto an affine set of row labels of dimension at most one. Any nonzero row it meets would contain at least 128 points of the flat, costing at least $8(128-12)=928>816$. Hence $d=0$ or $1_Z$. In particular $16\mid h$ off $Z$.

## The row argument

Call a layer active if $h_t$ is nonzero somewhere on $P\setminus Z$. Each active layer requires $m_t\ge16$, and the pointwise inequality rules out having exactly one active layer. If any exist there are two or three. In the three-layer case each has size 16. At every point of $P\setminus Z$, each nonzero contribution must have the sign of $W$. For two layers the inequality forces equality of their values. For three, each value is $0$ or $\pm16$ and any opposing sign violates the inequality.

Choose a smallest active layer of size $l\le24$ and write $h$ for its transform. Outside $Z$ its nonzero entries have magnitude 16. Call this support $S$. In each nonzero row the part of $S$ in $P$ has size at most $34l/16$, by summing $A_jh$ and exchanging transforms. Thus each such row contains at most $12+34\cdot24/16=63$ points of $S$. If $l<24$, then $l\le22$ since every $h(0)$ is even. Summing $A_*h$ gives $|S\cap P|\le54\cdot22/16$. If $l=24$, there are just two layers of size 24 and no other changes. The same sign condition holds on all of $P$, including row zero. Thus
$$
 48|S\cap P|\le\sum_a (3A_*+A_0)(a)h(a)\le156\cdot24.
$$
In both cases $|S\cap P|\le78$.

The bit $(h-8d)/16\bmod2$ has degree at most four, since $d=0$ or the product of the three complemented row bits as an integer polynomial. Outside $Z$ this bit indicates $S$. Let $r$ be the dimension of the span of the occupied row labels in $S$. Among the seven restrictions $c\cdot j=1$ on the row label $j$, precisely $8-2^{3-r}$ meet $S$. Each nonempty restriction is on ten variables and has weight at least 64. The weights sum to
$$
 4|S|\le4(78+12(2^r-1))<96(8-2^{3-r})\qquad (r=1,2,3).
$$
Some restriction is therefore an affine six-flat. Since every row has size at most 63 within $S$, it splits into either four parallel four-flats or two parallel five-flats.

For each nonzero row $j$ its 12 points of $B$ lie in a four-flat of direction $L_j$. The seven $L_j$ intersect pairwise only at zero. These facts follow by forming the sets of pairwise differences of the 12 points and checking that they are subspaces of size 16 with the stated intersections.

* In the four-flat case, all seven nonzero rows have the same nonzero degree-four part, because fixing the row bits cannot change it. Each has weight 16 or at least 24, and all $k\ge4$ rows of weight 16 are parallel flats of some direction $L$. Indeed the top exterior product of the four normals determines their span as the linear forms whose exterior product with it is zero. These $k$ rows contain at most $\sum_j |L\cap L_j|\le k+15$ points of $B$ in total, summing over the $k$ labels. Hence $|S\cap P|\ge16k-(k+15)+12(7-k)\ge81$.
* In the five-flat case, every row has degree at most three. Each occupied row has weight at least 32, so at most three are occupied, since four cost at least $4(32-12)=80$. Their labels must be the three nonzero vectors in a plane. Otherwise a restriction $c\cdot j=1$ could isolate a single occupied row of size below 64. Pairing the third row with either known row of size 32 gives a restriction of size at most $63+32<96$, hence another six-flat. Thus all three rows are parallel five-flats of direction $L$. The dimensions $d_j=\dim(L\cap L_j)$ have pairwise sums at most five. The total number of points of $B$ in these rows is at most $\sum_j\min(12,2^{d_j})\le16$, by considering the largest dimension $4,3$ or at most two. Hence $|S\cap P|\ge96-16=80$.

Both cases contradict the bound of 78. There is no active layer.

## Recovering the support of the changes

To conclude, use a test vector $V$ supported on $P\setminus Z$. In each block $C$ with fixed nonzero $w$ frequency and fixed $s$ frequency there are 61 elements of $P$. For $a\in C\cap P$ set
$$
 V(a)=61\operatorname{sgn}W(a)-\sum_{c\in C\cap P}\operatorname{sgn}W(c).
$$
Its sum on each block is zero, giving $\widehat V=0$ at $u=v=0$. Direct transformation verifies $F\widehat V\ge1568$ everywhere else for each seed. Thus
$$
 0=\sum_a V(a)h_t(a)=\sum_{x\in D_t}F(x)\widehat V(x)
$$
forces every change to satisfy $u=v=0$. The subspace classification now gives precisely the stated 252 neighbors. The checker in [nearby.py](nearby.py) verifies the seed data and lists their masks in [nearby.txt](nearby.txt).
