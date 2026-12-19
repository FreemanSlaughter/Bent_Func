# Excluding model 9 by counting supports on three pairs

**Computer-assisted proposition.** In the odd case at $m=32$, the following undistinguished sixteen-point model cannot occur.
$$
 \begin{aligned}
 E= {} & \{963,961,962,588,580,584,432,400,\\
        & \quad 416,320,64,256,640,512,128,0\}.
 \end{aligned}
$$
Its label string in the catalog is `00011122245689af`.

We use the hyperplane count table, nine-flat bound and cubic moment identity. Write $q$ for the sum of the products on successive bit pairs starting at the least significant bit, and $\chi_r=(-1)^q$ on $r$ bits. Binary vectors are given by their integers and $\oplus$ denotes binary addition. There must be a set $U$ of size 32 with
$$
 Z(x)=\sum_{u\in U}\chi_{10}(u\oplus x).
$$
The value is 14 on $E$ and belongs to $\{-18,-10,-2,6\}$ elsewhere. Every affine hyperplane meets $U$ in eight to 24 sites. The binary moments of $U$ through degree three match those of $T=E\oplus d$, where $d=\bigoplus_{e\in E,\,q(e)=1}e=63$.

## Four-bit projection

Write a site as $(a,b)=a+64b$ with $a$ on six bits and $b$ on four. Let $f_b$ count the sites of $U$ above $b$, and let $h_b$ sum $\chi_6(a)$ over those sites. For $K_{xb}=\chi_4(x\oplus b)$,
$$
 (Z(0,x))_{x=0}^{15}=Kh,\qquad K^tK=16I.
$$
The second identity follows from the nondegenerate polar form of $q$ on four bits. Seven entries on the left are 14. Enumerate the four possibilities for each of the other nine and invert. Require $h$ integral and $\sum|h_b|\le32$. The parity vector of $h$ equals that of $f$. It differs from the projected parity vector of $T$ by a constant, since the difference is orthogonal to all monomials of degree at most three in four bits.

Choose nonnegative integers $k_b$ with $2\sum k_b=32-\sum|h_b|$ and put $f_b=|h_b|+2k_b$. The negative counts $(f_b-h_b)/2$ sum the bit $q(a)$ over each fiber. Consequently their binary moments through degree one in $b$ agree with the corresponding negative counts for $T$. Also apply the hyperplane bound to all nonzero linear forms of $b$.

## Supports and binary sums

Write $y=a\oplus63$ as three two-bit components $y_0,y_1,y_2$. Its support is the three-bit mask $s$ with bit $j$ equal to $[y_j\ne0]$. For $T$ the binary sum of $y$ in each fiber is zero. Indeed the low parts of $E$ are zero or occur in full triples of nonzero values on a single pair. For $U$ let
$$
 M(b)=\bigoplus_{(a,b)\in U} (a\oplus63).
$$
Each bit of $M$ annihilates degree two and lower in $b$ by cubic moment matching. Thus each bit is affine, by Reed–Muller duality on four bits. Each bit of the support of $M$ is the Boolean OR of two affine functions vanishing on the empty fibers. Enumerate these ORs independently for the three pairs. If $f_b=1$, then the support size of $M(b)$ is odd exactly when $h_b=1$, since $\chi_6(a)=(-1)^{3-|s|}$.

The score $\sum_{e\in E}\chi_{10}(u\oplus e)$ depends only on $b$ and $s$, and takes the values $10,2,-6$. The checker verifies this directly on all 1024 sites. Give each site cost $(10-\text{score})/8$. The total cost is
$$
 (32\cdot 10-16\cdot 14)/8=12.
$$

For every fiber list the eight counts $n_{bs}$ of sites of each support, using the given numbers $(f_b\pm h_b)/2$ of positive and negative sites. Support $s$ has capacity $3^{|s|}$. Test the required support of the binary sum by a subset calculation. For each support class start with zero as the sole attainable sum at size zero. Insert its distinct words one at a time, adjoining the old sums at size $k-1$ XOR the new word to the sums at size $k$, in decreasing order of $k$. Combine classes by all pairwise XORs. Keep a count vector only if at least one attainable sum has the required support. This is a necessary test even though the individual nonzero pair values are discarded.

Discard choices of the three ORs when the sum of minimum costs in the fibers exceeds twelve. For each remaining choice combine the count vectors into tables of exact total cost twelve, reserving the minimum costs of the unused fibers.

## Three-shift sums and the last tensor

For each $j=0,1,2$ let $D_j(b)$ sum $\chi_6(a)$ over sites of $U$ in fiber $b$ with $y_j=0$. The support counts give these signed sums. For a fixed $x$ on four bits, sum $Z(\delta,x)$ over the three low shifts $\delta$ nonzero just on pair $j$. This gives
$$
 \sum_{\delta} Z(\delta,x) = \sum_b K_{xb}(h_b-4D_j(b)).
$$
Indeed the sum of the three sign ratios on that pair is $-3$ if its original value in $a$ was binary $11$, and 1 otherwise. For $(j,x)=(0,15),(1,9),(2,6)$ the sum must be 42, and must be in $[-54,18]$ at every other $(j,x)$. Moreover $D_j$ modulo two counts the quadratic indicator of the original value $11$. Its moments against affine functions of $b$ agree with those computed from $T$.

Run `python3 model9.py` with Python 3.10 or later and NumPy. All calculations use integers. Counts after successive tests are as follows.

| Objects counted | Number |
|---|---:|
| Signed margins | 1,322 |
| Profiles after negative-count moments | 10,673 |
| Profiles after hyperplane cuts | 5,894 |
| Profiles admitting affordable masks | 17 |
| Profile and mask choices | 53 |
| Support tables of cost twelve | 9,785 |
| Tables after three-shift sums | 107 |
| Tables after moments of $D_j$ | 1 |

In the sole remaining table **exactly two sites have all three components of $y$ nonzero, both above $b=0$**. The cubic tensor
$$
 \sum_{(a,b)\in U}y_0\otimes y_1\otimes y_2
$$
must vanish over the binary field, since it vanishes termwise for $T$. Thus those two sites give identical nonzero simple tensors. This implies identical factors, since the projection of the support of a nonzero binary simple tensor onto each index gives the support of that factor. Both $a$ and $b$ would therefore coincide, contradicting distinctness. The checker also verifies the contradiction on all pairs of the 27 full-support words.
