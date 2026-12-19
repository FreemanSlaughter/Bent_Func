# Rank six at 36 marks

Let $W$ be the Walsh transform of an eleven-bit sign, divisible by 16 and bounded in magnitude by 48. Restrict $P=W/16$ to an affine ten-flat with all entries odd and 36 marks. Assume the residue sign has transform divisible by 16. Use the notation of the [earlier rank-six argument](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/b2joint/rank6.md). Thus
$$
 P=3s-4h,\quad h=s[|P|=1],\quad z=s+4h,\quad
 \widehat s=16r,\quad\widehat\sigma=8P,\quad\theta=r-2\sigma
$$
with $s$ a quartic sign and $\sigma$ ternary. Suppose $r\bmod2$ is quadratic of weight 448. In suitable coordinates $(b,u)$ on six and four bits this bit is $Q(b)=b_1b_2+b_3b_4+b_5b_6$. Write $O,N$ for the zeros and ones of $Q$ on six bits. Put $J$ for the map interchanging paired coordinates and $\chi=(-1)^Q$. Use the six-bit Walsh matrix $H_{bx}=(-1)^{b^tJx}$ and the ordinary four-bit Walsh matrix $H_4$. Dual coordinates are $(x,y)$.

**Proposition.** The quadratic $p$ associated below to the pure six-bit quartic satisfies $(\operatorname{wt}p,\operatorname{wt}(p+Q))\in\{(0,28),(16,24),(24,16),(28,0)\}$. Its corresponding polar ranks are zero, two, four and six. At ranks two and four the defects on $O$ are six isolated points projecting onto a specific six-set. At rank six the dual quadratic is exactly $Q$, and there are four or six defect units counted by squared cost.

If the pure six-bit quartic vanishes, the following stronger conditions hold. On $O$ there are exactly four or six sites $(b,u)$ of nonzero $\theta$, all of magnitude two. They occupy exactly two or three distinct rows $b$, with even counts per row. On $N$ the corresponding counts of sites of magnitude three are one and zero, with all others of magnitude one. In that case, in each block $y$ the number of marks $k_y$ belongs to
$$
 \{0,2,4\}\cup\{8,10,12,\ldots,20\}.
$$
The tests leave configurations open in each quartic type.

## A sparse correction

Parseval gives $\sum\theta^2=256+6\cdot36=472$, only 24 more than the minimum prescribed by parity. Put $d(b,u)=\theta(b,u)/2$ on $O$, zero elsewhere. Then $\sum d^2\le6$. In each block set
$$
 Z_y=Hz_y,\quad B_y=Hh_y,\quad T_y=Z_y/16,\quad D=3\theta-2\sigma.
$$
With $b$ fixed, subscript $b$ denotes a row in $u$. The transform identities give
$$
 H_4\theta_b=4T_{\cdot}(b),\qquad H_4 D_b=4B_{\cdot}(b),\qquad
 H_4\sigma_b=6T_{\cdot}(b)-2B_{\cdot}(b).
$$
Write $t=\chi s_y$ and $g=\chi h_y$. Conjugating the multiplier $\chi$ by $H/8$ gives kernel $\chi(x+x')/8$, so
$$
 Ht=-8t-32g-4Hg+2\chi\widehat d(\cdot,y). \tag{1}
$$
Indeed $Z_y|_O=8(H_4 d_b)(y)$, and $\chi=2[O]-1$.

## The pure quartic

The degree-$j$ coefficients of the transform of a degree-$a$ sign on six bits are divisible by $2^{j+\lceil(6-j)/a\rceil}$ by character expansion. In particular $Ht$ is constant modulo eight, and $Z_y$ is divisible by eight since $H_4\theta_b$ is even. The bit
$$
 p_y(b)=Z_y(b)/8\bmod2
$$
is quadratic in $b$. Its coefficient on a pair $I$ is the coefficient of the phase of $s_y$ on the complement of $JI$, where $JI$ denotes the mates of its two indices. Indeed the coefficient from $Hs_y/8$ is half the sum of the signs with both bits of $JI$ fixed to one. The $B_y/2$ term contributes zero in this degree. All pure quartic coefficients are independent of $y$ by the quartic degree bound in ten variables.

On $O$ the bit is the parity of $\sum_u d(b,u)$ and is independent of $y$. Since $O$ spans affinely, the whole bit is independent of $y$, say $p$. Let $e=|O\cap\{p=1\}|$. Then
$$
 2e=\operatorname{wt}(p)+\operatorname{wt}(p+Q)-28,\qquad e\le6.
$$
Nonzero quadratics on six bits have weight at least 16 and the next weight is 24. Both weights cannot be 16 simultaneously, since the sum of two rank-two forms has rank at most four. Hence $p=0$, $p=Q$, or the two weights in either order are 16 and 24. In the latter case the six-set is the intersection of $O$ with the support of the weight-16 word, an affine four-flat. All six rows have one defect $d=\pm1$ and there are no others.

There is also a constraint on signs. From (1) the transform $\widehat d$ is even. At the origin of a block the difference $(Ht-Hs_y)/4$ modulo two equals the number of negative signs of $s_y$ on $N$ modulo two, since $|N|=28$. This counts the coefficient of the full monomial in the product of its phase with $Q$, namely the sum $\tau$ of the three paired coefficients of $p$. As $Hs_y/4\equiv Hg\equiv k_y\bmod2$, equation (1) gives
$$
 \widehat d(x,y)\equiv 2\tau\pmod4.
$$
Thus the binary sum of the positions where $d$ is odd vanishes. For $p=Q$ the value of $\tau$ is one. The energy on $O$ divided by four is then at least four by Parseval, and at most six. It is even since $\widehat d(0)$ is even. A magnitude-two value of $d$ would have squared cost four. We count it with that multiplicity when stating the result in this case.

## Vanishing pure quartic

Assume henceforth $p=0$. Every $d$ row has even sum. A single magnitude-two value cannot occur, since it needs two other odd units to balance the sum modulo four and these two sites would have to coincide by the binary sum constraint. Thus $d$ has $n=0,4$ or 6 nonzero entries, all of magnitude one. When $n>0$ the energy left on $N$ forces $(6-n)/2$ sites with $|\theta|=3$, the rest having magnitude one. For $n=0$ the excess of 24 can come from three sites of magnitude three or one of magnitude five.

Now $T_y$ is integral. On $O$, $T_y=H_4 d_b/2$ and the absolute sum over $O$ is at most three. The signed sum is even by $4\mid\widehat d$. Thus the possibilities are zero, one entry $\pm2$, or two entries $\pm1$. Within any block $T_y\bmod2$ is cubic in $b$ with cubic coefficients on triples dual to the cubic phase of $s_y$ by the same complementary-index rule. This follows by taking the order-three coefficient of $Hs_y/16$ and noting that $4B_y/16$ contributes nothing in that order.

## Small nonempty blocks

Translate one mark to zero and normalize its sign to one. By affine changes on $b$ preserving $Q$ we may put the nonzero locations of $T_y|_O$ at zero or at zero and the unit of mask one. Indeed for $v\in O$, $v\ne0$, the map $b\mapsto b+(1+b^tJv)v$ preserves $Q$ and exchanges zero and $v$. The linear isometries are transitive on nonzero singular vectors by extension to hyperbolic bases. On the $x$ side these operations permute and modulate, preserving the marked origin and its sign.

The integer checker `blocks.cpp` enumerates normalized blocks with $1\le k_y\le6$. It solves for a cubic bit $T_y\bmod 2$ with the specified values on $O$ by binary elimination. In each case there are 64 possible cubic parts. Use the complementary-index rule, then try all quadratic and linear coefficients of the phase of $s_y$. Write $a,b'$ for the two possible prescribed entries of $Z_y$ at masks zero and one, setting missing entries to zero. By (1) every marked $x$ must satisfy
$$
 \left|s_y(x)\big(a+b'H_{x,1}-4\chi(x)(Ht)(x)\big)-176\right|
 \le 16(k_y-1).
$$
Indeed the self term in $t(x)(Hg)(x)$ is one. In particular $(Ht)(0)\le -16$, and (1) gives $(Ht)(0)\equiv4k_y\pmod8$. From the surviving sites enumerate all choices of $k_y-1$ others besides zero. Require the prescribed $Z_y$ on $O$, and on $N$ require integral $T_y$ with $|6T_y-2B_y|\le16$.

| $k_y$ | $a$ | $b'$ | Number of normalized blocks |
|---:|---:|---:|---:|
| 2 | 16 | 16 | 24 |
| 2 | 32 | 0 | 28 |
| 4 | 0 | 0 | 336 |
| 4 | 16 | 16 | 24 |

An odd-sized block would have at least seven marks, so at most five can occur. This parity is affine in $y$. In fact at a row $b\in O$ disjoint from the defects, $H_4\sigma_b=-2B_{\cdot}(b)$, and the reduction of the latter after division by two is affine by character expansion. Therefore every $k_y$ is even. The fifteen cuts avoiding $y$ contain each other block eight times, so $8(36-k_y)\ge15\cdot8$ by the [nine-flat bound](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/hyperplane/nine.md). This yields $k_y\le20$ by evenness.

## Excluding zero or one defect row

Suppose all defects of $d$ are confined to a single row $b_0$ or there are none, still with $p=0$. Then the restriction $T_y|_O$ is zero or has a single magnitude two. Let $R$ be the positions $y$ of the latter kind, so $|R|=n$ by Parseval. When $n=4$, $R$ is an affine plane, since a function of four unit entries with zero binary sum and positive sign product is a signed character on its supporting plane, up to overall sign. When $n=6$, the six elements of $R$ have zero binary sum, since the transform of the signed units $T_{\cdot}(b_0)/2$ is $4d_{b_0}$. In particular $R$ cannot contain a plane when $n=6$.

Let $c$ count blocks of size two, $j$ blocks of size four and $l$ blocks of size at least eight. There are at least six nonempty blocks. In fact they must span the affine four-space by the nine-flat bound, and if they were just five independent points each would be isolated by a cut and need eight marks. We use these additional conclusions of the block enumeration, invariant under the normalizations.

* Every size-four block is outside $R$. Its $B_y$ is divisible by four and on $N$ equals $2T_y$.
* Every size-two block lies in $R$. At $b_0$ it has $|6T_y-2B_y|=8$. On $N$ there is a row with $|T_y|=3$ and $|6T_y-2B_y|=14$.

At every fixed row $b$, Parseval gives $\sum_y(6T_y(b)-2B_y(b))^2\le256$. Hence $c\le4$ and at most one block of $R$ is empty, since it would contribute $12^2$. Also the parity of $T_y(b)$ is affine in $y$ by $H_4\sigma_b=6T_{\cdot}(b)-2B_{\cdot}(b)$ and evenness of $B_y$.

Call a row on $N$ ordinary if $\theta_b$ is a sign. No ordinary row can have $|T_y|=3$ at a size-two block. Otherwise $\sum_y T_y^2=16$ forces seven other odd entries in a halfspace containing this block. At most one of these is empty since $14^2+2\cdot6^2>256$. Size-four blocks cannot be odd there. Thus this halfspace contains at least seven nonempty blocks, at most four of size two and all others of size at least eight. Their marks total at least 32, more than the permitted 28.

It follows that $n=6$ is impossible. It would force $c=0$ and at least five large blocks inside $R$, too many. For $n=4$, the unique nonordinary row can pay $14^2$ only once, so $c\le1$. If $c=1$, we have $l\le3$ since $c+j+l\ge6$ and $2c+4j+8l\le36$. Take a row $b$ where the size-two block has $B_y(b)=\pm2$. Such a row exists by Parseval. The support of $B_{\cdot}(b)/2\bmod2$ has even cardinality and zero binary sum, since its transform is $2D_b$ and $D_b$ has constant parity. It must therefore consist of the size-two block and three large blocks, forming a plane. At least three of these four lie in $R$, so the plane equals $R$. The remaining blocks are of size four and at most two in number. To span, their images modulo this plane must be two independent nonzero points. A cut through the quotient then selects just one, violating the nine-flat bound.

## The last parity obstruction

Now $c=0$, $l\le3$ and $j\ge3$. Consider an ordinary row on $N$. If the parity of $T$ is nonzero, its eight odd entries form a hyperplane avoiding all size-four blocks. At most two size-four entries can be nonzero by the energy 16. The support of $H_4D_b$ therefore consists of at most five positions, since $B_y=2T_y$ on the size-four blocks and there are at most three large blocks.

Since $\theta_b=\operatorname{sign}(D_b)$, the affine span of that support contains the support of $T$. Indeed after modulation to put the span through zero, the sign inherits invariance under translations by the orthogonal complement. If the span had dimension three, it would equal the odd hyperplane, excluding the size-four blocks and leaving just three possible points to span it. Thus it has dimension four, with five affinely independent positions. A modulation, change of coordinates, translation and overall sign take $D_b$ to a positive combination of the constant and four coordinate characters. Its values are odd integers of magnitude at most five, so changing each coordinate shows all coefficients integral. Their sum is at most five, making each one. Its sign then sums to six, contradicting divisibility of $H_4\theta_b$ by four.

We have shown that $T_y\bmod2$ vanishes except possibly on the at most three nonordinary rows in $N$. Its degree is at most three on six bits, so the minimum distance eight forces it to vanish everywhere. Each empty block needs four rows of $|T_y|=2$ by $\sum_b T_y(b)^2=16$ and $|6T_y|\le16$. Each such row can be used only once by the energy bound 256. Only the 28 rows of $N$ and at most one row in $O$ are available. Thus at most seven blocks are empty. All nine nonempty blocks must have size four, so $n=0$. The seven empty blocks now use each of the 28 rows of $N$ exactly once.

Fix such a row. Let $v$ be the number of nonzero $T$ entries on size-four blocks. All have magnitude two. Hence
$$
 \sum_u\theta_b(u)^2=4(1+v),\qquad
 144+16v=\sum_y (H_4\sigma_b)(y)^2\le256.
$$
In particular $v\le7$. This rules out a site of magnitude five in $\theta$, which would need at least $25+15=40$ units of row energy. Thus the excess 24 comes from three sites of magnitude three. A row with $i$ such sites has $v=3+2i$, so $i\le2$. Some row must have $i=1$. On that row $H_4D_b=4B_{\cdot}(b)$ has five nonzero entries of magnitude 16. Inversion gives $|D_b|\le5$, impossible at the site with $|\theta|=3$ since $D=3\theta-2\sigma$. This proves the proposition.

## Reproduction

Compile with assertions enabled using `g++ -O3 -std=c++20 blocks.cpp -o blocks`, then run `./blocks`. Columns give the marked count, the two normalized entries of $Z_y$ and the number of blocks. The checker also verifies the size-two and size-four properties used above.
