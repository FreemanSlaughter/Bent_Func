# A sharp bound under scalar multiplication

**Theorem.** Let $F$ be a sign on $\mathbb F_8^3\times\mathbb F_2^2$ invariant under $(x,s)\mapsto(\lambda x,s)$ for all $\lambda\ne0$ in $\mathbb F_8$. Suppose $P=W/16$ is integral and $|P|\le3$. If the even positions form an affine eight-flat (B2), no such sign exists. If all positions are odd (B1), every affine ten-flat contains **at least 48** marks $|P|=1$. The bound is attained.

The symmetry here only uses the group of order seven. Neither squaring nor the simultaneous rotation in the construction is needed. The two branch hypotheses appear explicitly so the proof can be read independently of the general spectral reductions.

## Points, lines and frequencies

Put $A=F(0,\cdot)$ and let $B_q$ be the sign tuple over a nonzero triple with projective point $q$. Put $S=\sum_q B_q$ over the 73 points. Use the two-bit Walsh matrix $H$ and put $C_L=\sum_{q\in L} B_q$ for each line $L$. Write $P_0$ for the four quotients at zero moving frequency and $P_L$ for the common four quotients at the seven nonzero frequencies normal to $L$. The trace-character calculation in the construction gives
$$
 16P_0=H(A+7S),\qquad 16P_L=H(A-S+8C_L).
$$
In particular $HA\equiv2P_0\pmod7$. The entries on both sides are even, and their difference has magnitude at most ten. Therefore $HA=2P_0$, and inversion gives $S=A$. Consequently
$$
 P_L=HC_L/2,\qquad C_L=HP_L/2,\qquad
 \sum_{L\ni q}C_L=A+8B_q .
$$
The last equality counts the nine lines through $q$. Each other point occurs once. Every entry of $C_L$ is odd.

In B1, $HA$ has four entries of magnitude two, so the product of the four signs of $A$ is negative. In B2 the eight-flat contains the whole zero moving frequency slice, as proved below. Then $HA$ has just one nonzero entry of magnitude four and $A$ is a signed character. Multiplying $F$ by a signed character of $s$ permutes the frequency columns and possibly changes all signs. We may thus take $A=(1,-1,-1,-1)$ in B1 or $A=(1,1,1,1)$ in B2.

## A local cost on each of nine lines

Fix a point $o$, and call its nine incident lines the pencil. Let $b=B_o$. Suppose the 64 lines outside the pencil have only odd entries in $P_L$. Count their marks once per line and column, omitting the sevenfold multiplicity, and denote this count by $n$.

Fix a line $L$ in the pencil and a point $q\in L$ other than $o$. Of the nine lines through $q$, exactly one is in the pencil. On all the others each marked entry of $P$ contributes a signed column of $H$ to the corresponding $C$ modulo three, since $1/2\equiv-1\pmod3$. Entries of magnitude three contribute zero. Thus the sum of the contributions at $q$ is
$$
 A-C_L-B_q\pmod3.
$$
As $q$ ranges over the eight points, every outside mark is used once.

For $y\in\mathbb F_3^4$ let $d(y)$ be the minimum number of signed columns of $H$ summing to $y$. These columns are the eight sign vectors of product one. In fact $d(y)=\mathrm{wt}(H^Ty\bmod3)$ since $H^TH=4I\equiv I\pmod3$ and every nonzero coefficient is a sign. The checker also computes the distances by adding one column at a time. The counts at costs zero through four are $1,8,24,32,16$. For a proposed tuple $C=C_L$ the following minimum cannot exceed $n$.
$$
 M(C,b)=\min_{\substack{B_1,\ldots,B_8\in\{\pm1\}^4\\
                         \sum_i B_i=C-b}}
       \sum_{i=1}^8 d(A-C-B_i\bmod3).
$$
Here the constraint on the sum is integral. The program **pencil.py** starts at the zero sum with cost zero. At each of eight steps it appends each of the sixteen possible tuples, retaining only the least cost per sum. Costs above eleven can be discarded in all the tests below.

## Excluding B2

The even flat is invariant under dual scalar multiplication. The sum of the seven group maps in characteristic two is the projection onto the last two coordinates. Thus the invariant direction space of the flat splits into a subspace over $\mathbb F_8$ on the first coordinates and a binary subspace on the last two. Dimension eight forces dimensions six and two over the binary field. Summing the seven images of any point of the flat gives a point of the flat in the last two coordinates, hence in the direction space. The flat therefore passes through zero.

The moving part of the flat is a plane over $\mathbb F_8$, so its nonzero normals describe the pencil through one point $o$. There are three zeros in $P_0$. Each pencil tuple is in $\{0,\pm2\}^4$ and has one or three zeros, since $HP_L/2$ is odd. Let $Z$ be the total number of zeros. Comparing $\sum P^2=16384$ with the contributions of the 256 even and 1792 odd sites gives
$$
 14n+Z=192,\qquad Z\ge3+7\cdot9=66.
$$
Hence $n\le9$. For the 32 possible tuples with one zero and all sixteen $b$, the least $M$ is eleven. Thus all nine lines must have three zeros. This gives $Z=192$ and $n=0$. But for the eight possible tuples with three zeros and all sixteen $b$, the least $M$ is three. This excludes B2, including its endpoint $K=63$.

## Bounding the marks in B1

Here $P_0$ gives four marks, and the remaining 252 come from 36 marked line-column pairs by Parseval. A ten-flat in the frequency variables $(z,a)$ is given by one nonzero binary linear form taking a specified value, where $z$ is the moving coordinate and $a$ the two-bit column index.

First suppose the form depends only on $a$. For a fixed column write $c=(HA)_a/2=\pm1$, $T_q=c(HB_q)_a/2$ and $n_a=\#\{L:|P_{L,a}|=1\}$. Then $\sum T_q=1$, and the line sums of $T$ are $cP_{L,a}$. Squaring and counting incidences gives
$$
 657-8n_a=1+8\sum T_q^2,\qquad
 \sum_q(T_q-1)(T_q+2)=-63-n_a .
$$
For a point on no marked line in this column, $1+8T_q$ is zero modulo three by summing over its pencil. Thus $T_q$ is either 1 or $-2$. At other points the product is at least $-2$ by integrality. The union of $n_a$ lines has at most $8n_a+1$ points. Therefore $63+n_a\le2(8n_a+1)$ and $n_a\ge5$. The cut contains two columns and hence at least $2+7\cdot10=72$ marks.

For a nonzero moving part of the form there is a point $o$ giving that part by the trace pairing. The form vanishes on all seven scalar copies of every pencil normal and splits the seven copies of each outside normal into three and four. If the fixed part of the form is also nonzero, only two columns of the pencil can contribute zero copies. At most eighteen of the 36 marked pairs can do so. The total is at least $2+3(36-18)=56$.

For a purely moving form, the side through zero takes at least three copies of every pair. The other side has $4n$ marks. We finish by excluding $0\le n\le11$.

## The pencil test in B1

For each $b$ try $P_L\in\{\pm1,\pm3\}^4$, keeping $C=HP_L/2$ odd in every coordinate with $M(C,b)\le n$. Set $j=\#\{a:|P_{L,a}|=1\}$. The nine pairs $(C,j)$ must sum to
$$
 (A+8b,\ 36-n).
$$
Enumerate multisets of nine rows in nondecreasing index order. At each step, if any required component is outside the remaining row count times its range on the available rows, discard the partial choice. These are the exact results of **pencil.py**.

| $n$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|:----------------------|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|----:|----:|
| Pairs $(b,C)$ | 0 | 0 | 0 | 4 | 4 | 20 | 36 | 60 | 73 | 77 | 145 | 205 |
| Surviving $b$ | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 | 0 | 0 | 0 |

To exclude eight, use coordinatewise multiplication and put $b'=Ab$, $C'=AC$. Let $\mathbf1$ denote the all-ones tuple. In the six surviving cases $b'$ has two positive entries. For each such center all candidate rows have one of the following forms, also checked by the program.

| $C'$ | $j$ |
|:---|---:|
| $3\mathbf1$ | 0 |
| $\mathbf1$ | 4 |
| $4e_i-\mathbf1$ | 3 |

The sum of all entries of all nine $C'$ is four by the pencil sum. Thus one row is $\mathbf1$ and the other eight are of the third type. Comparing individual coordinates shows four of each type indexed by a positive entry of $b'$. In particular each column has an odd number of marks within the pencil, since the eight rows come in two groups of four identical tuples.

For the line with $C=A$, all eight points off the center require at least one contribution, since $A-C-B_q=-B_q$ is never zero modulo three. With eight outside marks, each point receives exactly one. The signed column there equals $-B_q$ as an integer vector since both are signs. Multiplication by $A$ takes the signed columns bijectively to the tuples $\pm(2e_i-\mathbf1)$, with one index per column. Let $v_i$ be the signed excess for index $i$. Summing the eight contributions gives
$$
 2v-\Big(\sum_i v_i\Big)\mathbf1=b'-\mathbf1 .
$$
Thus $\sum v_i=2$ and $v=(b'+\mathbf1)/2$. The outside counts have two odd and two even parities. Adding the pencil counts leaves mixed parities.

This is impossible. From $\sum T_q^2=82-n_a$ all four $n_a$ must have the same parity, since each $HB_q/2$ has either four odd or four even entries. This proves $n\ge12$. The word in the main paper has seven ten-flats with 48 marks by **verify.py**, proving sharpness.
