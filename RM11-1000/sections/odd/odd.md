# Odd residue on a ten-flat with 36 small coefficients

**Theorem.** Suppose an eleven-bit Boolean sign has Walsh spectrum divisible by 16 and bounded by 48 in absolute value. On an affine ten-flat with magnitudes 16 and 48, suppose exactly 36 sites have magnitude 16. In the odd residue case defined below the auxiliary quadratic has **polar rank ten**. On at least 28 of the 36 sites the sign $s$ is opposite to its dual quadratic sign $\chi^*$.

This is a restriction on such ten-flats. It leaves the rank-ten case open and is compatible with a nonlinearity-1000 function whose minimum count on such flats is 48.

## Setup

Use unnormalized Walsh transforms throughout. On the flat write
$$
 P=W/16=s(3-4t),\quad t=[|P|=1],\quad h=st,\quad
 \widehat\sigma=8P,\quad \widehat s=8r .
$$
Call the support of $t$ the marks. Here $\sigma$ is the half-sum of two modulated signs, hence ternary. The phase bit of $s$ has degree at most four, by expanding $(W+16)/32$ modulo two. Assume $r$ is odd everywhere. We use [the earlier odd-residue argument](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/hyperplane/odd.md) and [the nine-flat bound](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/hyperplane/nine.md).

Set
$$
 w=\widehat h/2=3r-16\sigma,\quad \chi=(-1)^q\equiv w\pmod4,\quad
 y=\chi w,\quad u=\chi\sigma,\quad v=\chi(r-6\sigma),\quad R=\chi r .
$$
The oddness of $w$ implies the marks have zero binary sum, by comparing $w$ at zero and the unit vectors. Expanding $q=(1-w)/2\bmod2$ shows $q$ is quadratic and its polar matrix is $\sum_{t(x)=1}xx^T$ over the binary field. In particular the diagonal vanishes.

Since $|w|\le18$ and $y\equiv1\pmod4$, the possible values in our enumeration order are
$$
 1,-3,5,-7,9,-11,13,-15,17 .
$$
Each determines the ternary $u\equiv-y\bmod3$, then $v=(y-2u)/3$ and $R=v+6u$. Parseval gives
$$
 \sum u^2=558,\quad \sum uv=-420,\quad \sum(v^2-1)/8=39.
$$
For example $\sum r\sigma=3072-4\cdot36$, $\sum r^2=16384$. At two distinct transform positions we have $|y|+|y'|\le28$. Indeed choose a sign for each character to minimize disagreements with $h$ on the marks. There are $18-|y|$ and $18-|y'|$ disagreements, respectively. Their disagreement with one another is an affine nine-flat containing at least eight marks.

Let $C=\sum R$, $M=\sum y$. The checker enumerates counts for the last six values using the budget 39 and solves for the first three by the other two equations and the total 1024. The pair bound leaves 8,083 histograms, all with $C\le-1648$. If $q$ has rank $2a$, its sign has Walsh absolute sum $1024\cdot 2^a$, so $|C|=|\langle\widehat\chi,s\rangle|/8\le128\cdot2^a$. This leaves ranks eight and ten.

## Rank eight and its four slices

Suppose the rank is eight. Choose coordinates $(x,b)$ of lengths eight and two on the ten-flat so that $\widehat\chi$ is supported on $b=0$. A translation multiplies $\chi,w,r,\sigma$ by a common character, preserving $y,u,v,R$. On the other side write the coordinates as $(X,l)$. Then $\chi$ depends only on $X$, and its eight-bit Walsh transform is $16\chi^*$ for a nonsingular quadratic sign $\chi^*$.

Write $s_b,h_b$ for the four restrictions. Let $j$ count the marks at $b=0$, and $k_1\le k_2\le k_3$ their counts on the three other slices. Let $D=\{x:s_0(x)=\chi^*(x)\}$ and $d=|D|$. Then
$$
 C=8\sum_x\chi^*s_0=16d-2048,\qquad M=32\sum_x\chi^*h_0.
$$
So $d\le25$. The indicator of $D$ is in $\mathrm{RM}(4,8)$. By the low-weight theorem of Kasami and Tokura (*On the weight structure of Reed-Muller codes*, IEEE Trans. Inform. Theory 16, 1970, pp. 752–759), $d$ is 0, 16 or 24. At 16 it is an affine four-flat, and at 24 a symmetric difference of two affine four-flats meeting in a plane. In particular every hyperplane meets $D$ in a multiple of four points.

The tests on $C$ and divisibility of $M$ by 32 leave 140 histograms, all with $-M/32$ even and at least ten. We need $j\ge-M/32$, with equality if $d=0$. Each two slices together contain at least eight marks by the nine-flat bound. Adding the three inequalities among the other slices gives $j\le24$, and $k_3\le36-j-8\le18$.

For each $X$, form one row from its four $y_l$ values. Define
$$
 V_b=\chi\,\widehat{s_b}/8=\tfrac14\sum_l(-1)^{l\cdot b}R_l,\qquad
 H_b=\chi\,\widehat{h_b}=\tfrac12\sum_l(-1)^{l\cdot b}y_l,\qquad Q=V_0 .
$$
The hats on the slices use eight bits. We have $R_l\equiv-1\bmod4$, so all $V_b$ are integral and the three for $b\ne0$ have parity opposite to $Q$, since $V_b+Q$ is a half-sum of two $R_l$. Also $H_b\equiv6V_b\bmod8$ by $y=3R-16u$. Up to permutation, the three pairs $(|V_b|,|H_b|)$ for $b\ne0$ depend only on the unordered row. They are obtained from the three ways of partitioning four entries into pairs.

Now
$$
 Q=-2+\chi\,\widehat{\chi^*1_D}/4 .
$$
In particular $|Q+2|\le d/4$, and $Q$ has constant parity. Indeed the transform in this formula is constant modulo eight. Its differences from the value at zero are $-2$ times sums of $\chi^*$ on hyperplane sections of $D$. These sums are multiples of four, since the section sizes are multiples of four and the number of negative signs there is even. The latter parity follows by summing a polynomial of degree at most $4+1+2=7$ over eight bits.

At $d=16$ the polar rank of the restriction of $\chi^*$ to $D$ is 0, 2 or 4. The nonzero magnitudes of $\widehat{\chi^*1_D}$ are respectively 16, 8 or 4, by the Walsh formula for a quadratic on four bits. At rank zero its support $W_0$ is an affine four-flat of direction $U^\perp$, with $U$ the direction of $D$. On $W_0$ we must have $Q=2$ throughout because $\sum_X(Q+2)=4d=64$. Thus the respective allowed sets of $Q$ are $\{-2,2\}$, $\{-4,-2,0\}$ and $\{-3,-1\}$.

On each slice $\widehat{h_b}$ is constant modulo four by the congruence for $H_b$. Thus its marks are even in number and have zero binary sum. This rules out size two. For $Q$ even, the nonzero-index slices have $H_b\equiv2\bmod4$, ruling out empty slices.

## Exact enumeration of rows

These choices give 789 systems. Each system fixes a histogram, $d,j,(k_1,k_2,k_3)$, and either a restriction rank at $d=16$ or a parity at $d=24$. Introduce a nonnegative integer multiplicity for each unordered row satisfying the stated restrictions, including that each $|H_b|$ fits the slice size under some assignment. For restriction rank four at $d=16$ the checker relaxes $Q\in\{-3,-1\}$ to odd $Q$ with $|Q+2|\le4$. This enlarges the systems and preserves every feasible table. Match the nine histogram counts and require
$$
 \sum_X H_0^2=256j,\qquad \sum_X QH_0=32j,\qquad \sum_X Q^2=1024
$$
by Parseval.

One extra inequality applies when $Q$ is even. Any nonzero-index slice with four marks has $|H_b|=2$ everywhere. At these entries $|V_b|\le7$ by direct row enumeration, and $H_b\equiv6V_b\bmod8$ implies
$$
 H_b V_b=V_b^2-3-32[|V_b|\ge5].
$$
Summing gives $128=1024-768-32N$, so exactly four entries have $|V_b|\ge5$. Require the total number of slots with $|H_b|=2$ and $|V_b|\ge5$ among the three nonzero-index slices to be at least four times the number of size-four slices.

Run **python3 odd.py** with Python 3.10 or later, assertions enabled, and **separators.txt** alongside. Each nonblank line is an integer vector $z$ for the corresponding system $Ax=b$, with the last column a negative slack column for the inequality. The checker verifies $z^TA\le0$ and $z^Tb>0$ directly, excluding 778 systems. The optional **generate.py** uses SciPy to find such vectors. The verification needs only the Python standard library. For the remaining 11 systems, rational row reduction of the first twelve equations leaves at most two free variables. Their ranges are bounded by the histogram counts. Enumeration and the inequality leave 42 integer tables.

## Incidence and energy

In all 42 tables the nonzero-index slices have only $|H_i|=2,6$. Let $L_i$ be the set of $X$ where $|H_i|=6$. Parseval gives $|L_i|=8(k_i-4)$. For six marks the set $L_i$ is an affine four-flat. Indeed, the six distinct points have zero sum, and no proper nonempty even subset can have zero sum since that would require a repeated point. Their affine span has dimension four with direction $A_i$. Absolute transform value six means perfect alignment up to a common sign, a consistent system of affine equations with solution direction $A_i^\perp$.

In the four tables with a size-four slice, $L_1$ is empty. The rows with exactly two large magnitudes give $|L_2\cap L_3|$. For sizes $(4,6,8)$ this exceeds 16, and for $(4,6,6)$ it is seven, impossible for two affine flats.

The other tables have $j=18$, $k_i=6$ for all three slices and $Q=\pm2$ everywhere. Thus $\widehat{h_0}\equiv4\bmod8$ and the second binary moments of its marks vanish, by the degree-two coefficients of the character expansion. Consequently the nonsingular polar matrix $J$ of $\chi$ on eight bits satisfies
$$
 J=P_1+P_2+P_3,\qquad P_i=\sum_{x\text{ marked in slice }i}xx^T .
$$
Each $P_i$ is alternating with image $A_i$ and rank four. Translation preserves it by the even count and zero sum. In affine span coordinates the points become zero, four units and their sum, giving the invertible matrix $I+\mathbf1\mathbf1^T$. Hence $A_1+A_2+A_3$ is the whole space, so the three directions of $L_i$ have zero common intersection.

Write $n_t$ for the number of rows in exactly $t$ sets $L_i$. Then $e=n_3$ is zero or one. The three pairwise intersection sizes are zero or powers of two and sum to $n_2+3e$. Inside any $L_i$ the two pair intersections have directions with trivial intersection when both sets are nonempty. Their sizes therefore multiply to at most 16, with equality forcing $e=1$ because complementary affine spaces intersect. These checks leave eight possibilities across all tables.

The checker next enforces the energy $\sum_X V_i^2=1024$ separately for each slice. If the opposite pair intersection has size $z$, this slice has a large magnitude in $n_2+3e-z-2e$ of the rows of type two, and in $16-e$ minus that count of the rows of type one. On rows of types zero and three the three absolute pairs coincide. On types one and two the checker accumulates attainable sums of $V_i^2$ by choosing any slot per row and tracking the number of large magnitudes. This ignores the assignments to the other slices, a relaxation that preserves every actual solution.

## The final incidence pattern

Exactly one possibility remains. Here $d=16$, the restriction of $\chi^*$ to $D$ has rank zero, all three pair intersections have size four and $e=1$. Inside $W_0=\{Q=2\}$ the counts of types zero through three are $(3,9,3,1)$. Thus the three positive sizes $|L_i\cap W_0|$ sum to 18. The only power-of-two partitions are $(1,1,16)$ and $(2,8,8)$. The first would make $W_0$ equal to one $L_i$, forcing the other sizes to be four.

For the second, put $T=U^\perp$, the direction of $W_0$. The dual quadratic has polar matrix $J^{-1}$, as can be seen by completing the square in its Walsh sum. Since $U$ is isotropic for $J^{-1}$ of half the ambient dimension, $J^{-1}U=T$ and $J$ vanishes on $T\times T$.

Each $P_i$ as a bilinear form has radical $A_i^\perp$, so its restriction to $T$ is pulled back from a nonsingular alternating form on a four-space. The image of $T$ in that quotient has dimension
$$
 4-\dim(T\cap A_i^\perp)=4-\log_2|W_0\cap L_i| .
$$
The three dimensions are $3,1,1$. On each line an alternating form vanishes, whereas on a three-space in a nonsingular alternating four-space it cannot vanish. Thus $P_1+P_2+P_3$ is nonzero on $T\times T$, contradicting the equality with $J$. This excludes rank eight.

## What remains at rank ten

Now $\widehat\chi=32\chi^*$. Write $p$ for the number of marks with $s=\chi^*$, and $B$ for the total count of $y\in\{-11,-15,17\}$. Then $M=16(2p-36)$. The number $p$ is even. Indeed $w(0)$ odd makes the number of negatives of $s$ on the marks odd. In paired coordinates the five quadratic monomials of the dual each sum to one modulo two on the marks by the second moment identity. Its affine terms sum to zero, so the number of negatives of $\chi^*$ there is odd too.

Use the earlier odd-residue indicator
$$
 E=1+\sigma+\binom{(1-y)/4+1}{2}\pmod2.
$$
The degree-eight coefficient argument in the linked proof applies unchanged, since it uses the rank ten and the divisibilities of the character sums. Its second moment matrix has rank ten and its zeroth and first moments vanish modulo two, so $\mathrm{wt}(E)\ge12$. Applying these tests to the original histograms gives
$$
 \mathrm{wt}(E)=30-2p-2B,\qquad
 \#\{x:s(x)=\chi^*(x)\}=512+C/8=288-4p-8B .
$$
These identities can also be checked by substituting the nine values into the moment sums. Thus $p+B\le9$ and $p\le8$. The remaining 533 histograms split as follows.

| $p$ | 0 | 2 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|
| Histograms | 149 | 140 | 119 | 86 | 39 |

These are necessary conditions. No extension to a full spectrum is asserted for any histogram.
