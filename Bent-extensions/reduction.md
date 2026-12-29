# Only a cubic extension could work for the quadratic (14,6) example

Freeman Slaughter · University of South Florida · fslaughter@usf.edu

Consider the [explicit map](quadratic14.py) with [no quadratic extension](quadratic14.md). The argument below excludes all degrees other than three for an arbitrary extending bit. It leaves the existence of such a cubic open.

## 1. The parity space

Write $x_T$ and $F_S$ for products of distinct input and output bits. Put $J=\{1,\ldots,6\}$. The all-ones fiber of $F+L$ has size $256+2\sum_{a\ne 0}\epsilon_a$ for any affine $L$, where the 63 summands are signs. Its size is therefore two modulo four. If $(F,g)$ is bent, the sum of $(-1)^g$ over the same fiber is twice a sum of 64 signs, hence divisible by four. Thus $g$ has odd weight there. Taking differences in the rows of $L$, exactly as in Section 3 of the [eight-input note](nonextendable.pdf), gives
$$
 \langle g,x_T F_S\rangle=0\quad (|S|+|T|\le 6,\ S\ne J),\qquad
 \langle g,F_J\rangle=1 .
$$
Inner products are binary and taken over all 16,384 inputs. The first set of rows has rank 15,969 by [binary elimination](reduction.py), so its orthogonal space has dimension 415.

This space has a useful description.

* All 106 squarefree input monomials of degree at most two belong to it by degree. A Boolean polynomial of degree below 14 sums to zero modulo two.
* For homogeneous input cubics only the 84 equations with $|S|=5$ and $|T|=1$ can contribute, again by degree. They have rank 70 on the 364 cubic coefficients. The remaining dimension is 294.
* The 15 products $F_i F_j$ with $i<j$ also belong. The product with a test row has degree at most 13 unless $|S|=4$, $|T|=2$ and both indices are outside $S$. In that case $F_J$ has degree 11, so the degree is still at most 13. The 15 degree-four parts are independent by elimination.

These dimensions sum to 415. Hence $g=C+Q(F)$, with $\deg C\le3$ and $Q$ a homogeneous squarefree quadratic in six variables. Neither $Q(F)$ nor the terms of $C$ of degree at most two affect the odd equation. In fact $Q(F)F_J$ is a scalar multiple of $F_J$, whose weight is 238. Write $C_3$ for the cubic part of $C$. The functional $\langle C_3,F_J\rangle$ raises the rank 70 to 71. The odd equation is consistent at this stage.

## 2. Counts modulo four

For $s=1,2$, choose $s$ distinct output coordinates, possibly after an invertible linear output change, and $5-s$ distinct input coordinates. Let $P$ be their product. A bent extension requires
$$
 \operatorname{wt}(gP)\equiv0\pmod4.
$$
To see this, count points where all six selected bits including $g$ are one. Character inversion gives $2^{14-6}=256$ from the constant character. Nonempty input-only characters sum to zero. The remaining $(2^{s+1}-1)2^{5-s}$ characters contribute two times a sign each. Their number is even, proving the congruence.

We will use two elementary rules. The weight of a binary sum of functions is congruent modulo four to the sum of their weights minus twice the sum of all pairwise intersection sizes. This follows pointwise by expanding the parity of a sum as an integer. Further, the weight of $x_U$ times a product of $b$ quadratics is divisible by four if $|U|+2b\le11$. Indeed expand each quadratic as a binary sum of monomials using the same integer identity. Modulo four, the terms with coefficient one have degree at most $|U|+2b$, and the terms with coefficient minus two have degree at most $|U|+2b+2$. Each monomial of degree $d$ has weight $2^{14-d}$.

By the symplectic normal form of an alternating form, after changing output basis and absorbing a linear combination of outputs in $C$, one can write
$$
 g=C+H_1H_2+\cdots+H_{2r-1}H_{2r},
 \qquad H=AF,\quad A\in{\rm GL}(6,2).
$$
Here $2r$ is the polar rank of $Q$. For $s=1$, each individual summand after multiplication by $P$ has weight divisible by four by the rules above, expanding $C$ into monomials. In the pairwise intersections only two distinct output pairs together with an output outside those pairs can reach degree 14.

If $r=2$, take $P=H_5 x_T$ with $|T|=4$. If $r=3$, take $P=H_1 x_T$. In each case exactly one pair of summands can contribute. Its five distinct output factors must give a product orthogonal to every $x_T$ of degree four. This is impossible. The six fivefold products of the $F_i$ have independent parts of degree ten, as checked by [quartic_check.py](quartic_check.py) by pairing with the complementary four input bits. This independence persists under an invertible output change because the degree-ten parts transform by the fifth exterior power of $A$. Equivalently, repeated factors drop in degree and the other coefficients are five-row minors. Thus $r\le1$.

## 3. Excluding the 651 remaining planes

If $r=1$, write $g=C+(u\cdot F)(v\cdot F)$, where $u,v$ span a plane in $\mathbb F_2^6$. Replacing its basis changes the product by at most a linear combination of outputs, absorbed into $C$. Take $P=F_iF_j x_T$ with $|T|=3$, $i<j$. The individual weights are divisible by four since $3+2\cdot4=11$ for the output product and $3+3+2\cdot2=10$ for an input cubic monomial. Two cubic monomials intersect in degree at most 13 after multiplying by $P$. Thus the remaining necessary equations are
$$
 \langle C_3,(u\cdot F)(v\cdot F)F_i F_j x_T\rangle=0 .
$$
The lower terms of $C$ drop out by degree. Only products of four distinct output coordinates contribute. For each plane, join these rows on the cubic coefficients to the 84 homogeneous rows from Section 1. In **each of the 651 cases** the enlarged row span contains the row $\langle C_3,F_J\rangle$, contradicting the required odd value. The checker enumerates the unique reduced binary bases with low pivots first. It suffices to use $i,j$ outside the two pivot columns. There are $(63\cdot62)/(3\cdot2)=651$ planes.

Consequently $r=0$ and the odd equation forces degree exactly three. The 293 free homogeneous cubic coefficients after the odd condition, together with lower-degree terms, still have to meet the bent conditions. This computation does not decide whether they can.

## Reproduction

Run the following from this directory with Python 3.10 or later. The scripts require only the standard library. The second command is the most expensive.

~~~bash
python3 quadratic14.py
python3 reduction.py
python3 quartic_check.py
~~~
