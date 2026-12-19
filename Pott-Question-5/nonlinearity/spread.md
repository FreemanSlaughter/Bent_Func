# The eight-input nonlinearity bound for a spread of derivative kernels

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

All vector spaces are binary. Write $V=\mathbb F_2^8$ and $U=\mathbb F_2^4$. For a Boolean function $g$ let $W_g(u)=\sum_x(-1)^{g(x)+u(x)}$.

**Theorem.** Let $B,H:V\to U$ and suppose $bB+hH$ is bent whenever $b,h\in U^*$ and $b\ne0$, where $U^*$ denotes the dual space. Assume that there is a spread $\mathcal D$ of $V$ into 17 four-dimensional subspaces and that for every $D\in\mathcal D$ and $a\in D\setminus\{0\}$, the fibers of $x\mapsto B(x+a)+B(x)$ are the cosets of $D$. Then the minimum component nonlinearity of $(B,H)$ is at most 64.

This covers $B(x,y)=xy$ over $\mathbb F_{16}$, since for $a=(s,t)\ne0$ the derivative is $tx+sy+st$, with kernel of its linear part the field line through $a$. The norm $B(z)=z^{17}$ from $\mathbb F_{256}$ is another example, with the same field lines as kernels. For the norm the linear part of the derivative at $a$ is $a^{16}z+az^{16}$. The hypothesis is unchanged on adding an affine map to $B$. No plateauedness or degree assumption on $H$ is needed.

## Agreement of absolute Walsh spectra

Fix $f=hH$ with $h\ne0$. For a direction $D$ the restrictions of $f$ to the 16 parallel cosets of $D$ have the same absolute Walsh transform $r_D(v)$ at each $v\in D^*$. In fact, for every $a\in D\setminus\{0\}$, the sum of $(-1)^{f(x+a)+f(x)}$ on a fiber of the derivative of $B$ is independent of the fiber. Its Fourier transform in the fiber label vanishes away from zero by bentness of $bB+f$. Thus all 16 restrictions have the same autocorrelation, giving the assertion by Fourier transformation. The choice of affine origin in a coset affects only signs.

For $u\in V^*$, write $r_D=r_D(u|_D)$ and $W=W_f(u)$. The 16 restricted sums of $(-1)^{f(x)+u(x)}$ on the parallel cosets are each $\pm r_D$. Consequently
$$
 W\in 2r_D\mathbb Z,\qquad |W|\le16r_D,\qquad
 \sum_{u':\,u'|_D=u|_D} W_f(u')^2=256r_D^2 .
$$
The last equality follows by Parseval on $V/D$. Since the annihilators $D^\perp$ also form a spread, summing the identity over $D$ gives
$$
 \sum_{D\in\mathcal D} r_D^2=256+W^2/16. \tag{1}
$$

Every $W$ is divisible by 32. Indeed each fiber $B^{-1}(y)$ has odd size, since inversion expresses its size as 16 plus fifteen signs using bentness of $bB$ for $b\ne0$. Likewise
$$
 W+\sum_{b\ne0}(-1)^{b(y)}W_{bB+f}(u)
  =16\sum_{x:B(x)=y}(-1)^{f(x)+u(x)}.
$$
Both the sum over $b\ne0$ and the right side are 16 modulo 32.

## A component of large amplitude

Suppose for contradiction that every nonzero component of $(B,H)$ has Walsh magnitude below 128. Then $|W|\in\{0,32,64,96\}$. At least one $f=hH$ has a coefficient of magnitude 96. For completeness, for a map $A:V\to V$ write $N_a(y)=\#\{x:A(x+a)+A(x)=y\}$. Two applications of Parseval give
$$
 \sum_{c\ne0}\sum_u W_{cA}(u)^4
 =256^2\sum_{a\ne0,y}N_a(y)^2
 \ge 2\cdot255\cdot256^3,
$$
because the nonzero-direction counts are even. For $A=(B,H)$ the 240 bent components each contribute $256^3$. If the other 15 components have magnitude at most 64, each contributes at most $64^2\cdot256^2=16\cdot256^3$, contradicting $240+15\cdot16<510$.

Call $D$ odd for $f$ if its restrictions have odd weight. This condition is equivalent to $r_D(v)\equiv 2\pmod4$ for every $v$, by the weight formula and the even weight of each linear form. At a frequency with $|W|=96$, each $r_D$ is an even divisor of 48 between 6 and 16, hence one of $6,8,12,16$. By (1), writing $n_i$ for the respective multiplicities,
$$
 28n_8+108n_{12}+220n_{16}=832-17\cdot36=220.
$$
The possibilities are $n_6=16,n_{16}=1$ or $n_6=12,n_8=4,n_{12}=1$. Thus there are 16 or 12 odd directions.

## Structure of every component with an odd direction

Conversely, if a component has an odd direction, its 16 restricted magnitudes for that direction must be 2 or 6. Indeed each is nonzero, and its frequency slice must contain a nonzero coefficient by the slice Parseval formula. Neither 10 nor 14 divides any of $16,32,48$. Restricted Parseval gives precisely six 6's and ten 2's. For each such slice, the only possible nonzero magnitude is $16r_D$ by divisibility and the upper bound. Slice Parseval then gives exactly one nonzero coefficient per slice. In particular this component also attains 96, so it too has either 16 or 12 odd directions. Its Walsh support $T$ consists of 16 points, six of magnitude 96 and ten of magnitude 32.

For any even direction, each frequency slice satisfies
$$
 \sum_{u'\text{ in slice}} (W_f(u')/32)^2=(r_D/2)^2\equiv0\pmod4 .
$$
Hence each slice meets $T$ in a multiple of four points. If there are five even directions, each contributes at least $4\binom42=24$ unordered pairs of points in common slices. Every pair is counted in exactly one direction because the annihilators form a spread. Since $5\cdot24=\binom{16}2$, every nonempty slice of every even direction must contain exactly four support points. For such a slice, if $k$ of its four magnitudes are 96 then $4+8k=(r_D/2)^2$, forcing $k=0$ or $4$. This is impossible since the six magnitudes of 96 would have to be partitioned into groups of four.

Thus there is exactly one even direction $D_0$. Every pair of distinct support points lies in a common slice in this direction. Consequently $T$ is a coset of $D_0^\perp$, and by Fourier inversion $f$ differs by a linear form from a function on the four-dimensional quotient $V/D_0$.

## A common quotient and contradiction

Any two components with an odd direction must have the same exceptional direction $D_0$. Otherwise their Walsh supports are cosets of complementary subspaces. By the Walsh product formula each coefficient of their sum is a single product divided by 256, of magnitude $4,12$ or $36$, contradicting divisibility by 32. At least one such component exists by the fourth-moment bound. Adding it to any component with no odd direction gives another component with an odd direction by additivity of weight parity on each coset. Therefore every component comes from the same quotient up to affine terms, so $H$ equals $G\circ\pi$ plus a linear map, with $\pi:V\to V/D_0$ and $G:V/D_0\to U$.

Every nonzero component of $G$ must have Walsh magnitudes below 8, since the lift multiplies these by 16. The masks giving even-weight components form a subspace of dimension at least three. For each of its nonzero masks all coefficients are multiples of four of magnitude at most four, hence all have magnitude four by Parseval. This would give a vectorial bent function from four to three bits, which is impossible. Indeed each fiber size would equal 2 plus half the sum of seven signs, a noninteger. This contradiction proves the theorem.

This argument treats a specified family of bent projections $B$. It does not establish that every eight-input map with the maximum number of bent components admits such a projection.
