# A projective-plane construction at nonlinearity 1000

We give the function by thirteen rows of signs and verify its Walsh spectrum by sums over nine points at a time. The accompanying file `word1000.hex` is its truth table, with the least significant bit representing input zero. The two constructions agree entry by entry.

## Coordinates

Put $K=\mathbb F_2[\alpha]/(\alpha^3+\alpha+1)$. Label a field element $a_0+a_1\alpha+a_2\alpha^2$ by the digit $a_0+2a_1+4a_2$. The input $(u,v,w,s)$ belongs to $K^3\times\mathbb F_2^2$ and has integer index $u+8v+64w+512s$ using these digits and the binary label $s\in\{0,1,2,3\}$. Let $F=(-1)^f$. Tuples of signs below use the order $0,1,2,3$ of the last two bits.

Use the 73 points of $\mathrm{PG}(2,8)$. A three-digit label $abc$ denotes the projective point with coordinates $(a,b,c)$ normalized so its last nonzero coordinate equals one. Set
$$
 R(a,b,c)=(b,a+b,c),\qquad D(a,b,c)=(a^2,b^2,c^2),
$$
renormalizing after each map. These permutations commute and each has order three. For a tuple $t$ define $Jt=(t_0,t_3,t_1,t_2)$. Set $F(0,0,0,\cdot)=A=(+,-,-,-)$. At a nonzero triple take $F(u,v,w,\cdot)=B_{[u:v:w]}$. The table specifies $B$ at representatives, with
$$
 B_{Rp}=J B_p,\qquad B_{Dp}=B_p .
$$
The last two columns are for verification. In them $H$ is the two-bit Walsh transform.

| $p$ | Size | $B_p$ | $C_p$ | $HC_p$ |
|:---|---:|:---|:---|:---|
| 001 | 1 | `+---` | $(-3,3,3,3)$ | $(6,-6,-6,-6)$ |
| 010 | 3 | `-+++` | $(-1,1,1,1)$ | $(2,-2,-2,-2)$ |
| 011 | 3 | `-+++` | $(-3,3,3,3)$ | $(6,-6,-6,-6)$ |
| 021 | 9 | `+-++` | $(-3,-3,3,-3)$ | $(-6,6,-6,-6)$ |
| 031 | 9 | `-+--` | $(3,3,-3,3)$ | $(6,-6,6,6)$ |
| 121 | 9 | `--++` | $(3,3,-3,3)$ | $(6,-6,6,6)$ |
| 131 | 9 | `++--` | $(-3,-3,3,-3)$ | $(-6,6,-6,-6)$ |
| 210 | 3 | `----` | $(1,-1,-1,-1)$ | $(-2,2,2,2)$ |
| 241 | 3 | `+---` | $(3,-3,-3,-3)$ | $(-6,6,6,6)$ |
| 251 | 9 | `-+-+` | $(3,-3,-3,-3)$ | $(-6,6,6,6)$ |
| 261 | 3 | `++++` | $(-5,1,1,1)$ | $(-2,-6,-6,-6)$ |
| 271 | 9 | `+---` | $(-1,5,1,1)$ | $(6,-6,2,-6)$ |
| 310 | 3 | `++++` | $(3,-3,-3,-3)$ | $(-6,6,6,6)$ |

## Verification by line sums

Use the symmetric nondegenerate $K$-bilinear form
$$
 [(a,b,c),(u,v,w)]=av+bu+cw.
$$
On vector representatives before normalization, $R$ preserves the form and $D$ squares its value. Rescaling preserves the zero relation, so both maps preserve incidence. For each projective point $p$ put
$$
 C_p=\sum_{q:\,[p,q]=0} B_q .
$$
There are nine summands because the kernel is a two-dimensional $K$-space. The two rules for $B$ imply $C_{Rp}=J C_p$ and $C_{Dp}=C_p$. Since the cycle $1\mapsto2\mapsto3\mapsto1$ is a linear permutation of the two-bit space, $H J t$ permutes the entries of $Ht$.

All the finite calculations in the table can be reproduced as follows. For each first-column point $p$, take $D^i R^j p$ for $0\le i,j<3$, assigning $J^j B_p$ to that point. Checking repeated assignments gives equality in every case, and the indicated orbit sizes total 73 with no overlaps. Adding these tuples once per point gives
$$
 \sum_q B_q=(1,-1,-1,-1)=A.
$$
For each of the thirteen representatives sum the tuples where $av+bu+cw=0$ to obtain the fourth column. For example at $001$ the nine points have $w=0$. The three orbits represented by $010,210,310$ give the total $(-3,3,3,3)$. Applying the four-point Walsh matrix gives the last column. The script `geometry.py` performs these steps and tests every tuple and incidence count.

Index moving frequencies by $z\in K^3$ with additive characters $(-1)^{\operatorname{Tr}([z,x])}$. Nondegeneracy of the trace pairing gives all binary characters. For $z\ne0$ the sum of this character over the seven nonzero multiples of $q$ is seven if $[z,q]=0$ and minus one otherwise. Thus the transform over the first nine bits, still a tuple indexed by the last two inputs, equals
$$
 A-\sum_q B_q+8C_{[z]}=8C_{[z]}.
$$
For $z=0$ it equals $A+7\sum_q B_q=8A$. Transforming over the two remaining bits yields $8HC_{[z]}$ or $8HA$, respectively. Here $HA=(-2,2,2,2)$. The largest absolute coefficient is therefore **48**.

Count each row of the last column seven times its orbit size, and include the four frequencies from the origin. The signed histogram is

| Walsh coefficient | $-48$ | $-16$ | $16$ | $48$ |
|---|---:|---:|---:|---:|
| Multiplicity | 882 | 106 | 150 | 910 |

The nearest affine distance is $1024-48/2=1000$. The second checker `explicit.py` constructs the same word by orbits on the 2,048 inputs and sums all Walsh coefficients directly. It also checks that the Boolean polynomial has degree seven and that its truth table has weight 1,032.
