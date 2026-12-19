# Arbitrary changes on a nine-dimensional flat

**Theorem.** Let $b$ be a bent Boolean function in twelve variables and let $U$ be an affine nine-flat. Assume the nonzero Walsh coefficients of the restriction of $b$ to $U$ have a common magnitude, and their support is affine. If a balanced function $f$ agrees with $b$ outside $U$, its nonlinearity is at most **2010**. The maximum over this family is 2010.

In particular this holds for **every quadratic bent function and every nine-flat**, with no restriction on the changes inside it. A quadratic of polar rank $2r$ on nine variables has Walsh support an affine $2r$-flat, with magnitude $2^{9-r}$ there, by factoring into independent hyperbolic pairs and a linear part. For the Maiorana–McFarland function $x\cdot\pi(y)+h(y)$ the same theorem applies to $U=\mathbb F_2^6\times L$ whenever the three-flat $L$ maps to an affine three-flat under $\pi$. Summing over $x$ gives support $\pi(L)\times\mathbb F_2^3$.

[Cipher-loom and Lopin, iis:2611.00031, Proposition 1](https://isitsolved.com/journal/2611.00031/asymptotic-bent-ball-separation-hypercube-uncertainty-and) give the corresponding spectral reduction for the product model. We prove the required binary assertion directly. The real-valued hypercube uncertainty conjecture there is a separate question.

**Proof outline.** In suitable coordinates six frequency bits parametrize the support of the restricted bent spectrum. The other three index eight slices. A budget on the seven off-support slices forces all nonconstant rows to lie in a five-flat. The complementary half then has a transform of constant nonzero magnitude on a quadratic support. Its structure leaves a four-variable rounding problem.

## The reduced problem

Use signs throughout and write hats for unnormalized binary Walsh transforms. Translate the input so $U$ is linear, and negate both signs if needed so $\widehat b(0)=64$. Suppose for contradiction $\|\widehat f\|_\infty\le72$. For each frequency on $U$, the correction $\widehat f-\widehat b$ is constant on its eight extensions. At zero the correction is $-64$, so all eight bent coefficients must be $64$. Averaging over extensions gives the transform of the restriction to $U$, by orthogonality. Thus its nonzero magnitude is 64 and Parseval gives support of size 64, a linear six-space by hypothesis.

On that space the extended bent coefficients are constant in each fiber, so the restricted transform of $f$ equals the full transform on the fiber. On the complement both signs occur equally often, forcing the correction to have magnitude at most eight. In adapted coordinates the restricted sign $g(x,y)$ on six plus three bits therefore satisfies
$$
 \widehat g(0,0)=0,\qquad |\widehat g(u,0)|\le72,\qquad
 |\widehat g(u,t)|\le8\quad(t\ne0).
 \tag{1}
$$
We show that such a sign cannot exist.

Define $r_t(x)=\frac12\sum_y g(x,y)(-1)^{t\cdot y}$ and $r=r_0$. At each $x$ these eight integers have the same parity, and their squares sum to 16. In particular $|r|\le4$, $\widehat r(0)=0$, $|\widehat r|\le36$. Put
$$
 D=\sum_x(16-r(x)^2)=\sum_{t\ne0}D_t,\qquad
 D_t=\sum_x r_t(x)^2=\tfrac1{64}\sum_u\widehat r_t(u)^2\le16.
$$
A defect is a site with $k_x=4-|r(x)|>0$. Let $a,b',c,d$ count defects of sizes $1,2,3,4$. Write $O$ for the sites where $r$ is odd, $o=|O|=a+c$. It is even since $r$ has sum zero.

## The energy bounds

For a sign on $l$ bits the integer multilinear coefficient of degree $j<l$ in its Walsh transform is divisible by $2^{j+1}$, by expanding the characters as products of $1-2u_i$. The top coefficient is divisible by $2^l$. Dividing a pointwise divisible function preserves integer coefficients by inclusion-exclusion. Thus balance makes $p=\widehat g/4\bmod2$ linear.

If $p$ is nonzero on the six-space $t=0$, half the entries in every other slice have magnitude four, giving $D_t\le10$ and $D\le70$. If $p$ is nonzero but vanishes on the six-space, four other slices have constant magnitude four and $D\le64$. In the first case the nonzero restriction of $p$ is exactly the linear form with coefficient vector $\bigoplus_{x\in O}x$, by expanding $\widehat r/2$.

If $p=0$, $Q=\widehat g/8\bmod2$ is quadratic with $Q(0,0)=0$. For $t\ne0$,
$$D_t=\tfrac14\operatorname{wt}(Q(\cdot,t)).$$
The slices have the same quadratic part in $u$. Its coefficients are $\sum_{x\in O}x_i x_j\bmod2$, from $\widehat r/4$. A nonzero quadratic part gives $D_t\le12$ by the quadratic weight formula, so $D\le84$. Otherwise write $Q(u,t)=L(t)\cdot u+q(t)$ with $L$ affine. If $L$ is not identically zero it is nonzero on at least three nonzero $t$, giving $D\le3\cdot8+4\cdot16=88$. If $L=0$, the quadratic $q$ vanishes at zero and has even weight on three bits. Hence $D\le96$, some nonzero $t$ has $D_t=0$, and $O$ is empty by common parity.

In summary, $D\le96$. Moreover **$D>88$ requires $O=\varnothing$ and $|\widehat r|\le32$**, since $Q(u,0)=0$ in that case.

## Finding a five-flat without defects

**Case 1. All rows are even.** The functions $r_t/2$ are integral and for $t\ne0$ have squared norm at most four, with Walsh peak at most two. If the norm squared is four the support is either a single point (necessarily among the $d$ sites with $r=0$) or four points forming an affine plane. Indeed, on four affinely independent points an affine sign could match all four signs, violating the peak bound. The same reasoning excludes squared norm three. The supports lie among the defects.

Here $3b'+4d=D/4\le24$, so the number of defects is at most eight. If at most six, they lie in an affine hyperplane. With seven defects $d\le3$ and $D/4=21+d$. If $j$ of the seven squared norms equal four, $21+d\le14+2j$, forcing $j>d$. Distinct one-point supports of squared norm four must use distinct sites by the row energy. Thus there is an affine plane among the seven sites, which gives a dependence and puts them in a hyperplane. With eight defects $d=0$ and $j\ge5$. Each site belongs to at most three planes counted with multiplicity by the same energy condition. Two distinct planes give independent affine dependences, so the eight sites again lie in a hyperplane.

**Case 2. Some row is odd.** Here $D\le88$. Let $m=\sum k_x$, an even number since $o$ is even. We have
$$
 D=7a+12b'+15c+16d=4m+3o+4b'.
$$
If $m\ge20$, then $o=2$ since $o$ is even and $D\le88$. Two distinct sites have nonzero sum so $p$ is nonzero on $t=0$, contradicting $D\le70$ in that case. Thus $m\le18$.

Round $r$ to $4s$ with $s$ a sign, choosing ties freely, and set $e=4s-r$. Then $\sum|e|=m$, so $|\widehat s|\le(36+m)/4\le13.5$ and $|\widehat s(0)|\le4.5$. If $s$ has odd weight (an odd number of negative signs), its Walsh coefficients are $2\bmod4$, hence of magnitude at most ten. Translate the sign by the binary sum of its negative sites and negate if needed. Its Walsh coefficients now all equal $2\bmod8$, by character expansion. Thus $|\widehat s-2|\le8$. But the average of $(\widehat s-2)^2$ is $68-4s(0)\ge64$, forcing equality everywhere and $|\widehat s(0)|\ge6$, impossible. This also excludes ties, since one tie permits an odd rounding. Hence $d=0$.

For even weight, $\widehat s/4\bmod2$ is affine. It cannot be constantly zero by Parseval and the small value at zero. Consequently at least 32 coefficients have magnitude 4 or 12. Comparing Parseval to the baseline $8^2$ gives at least twelve coefficients of magnitude 12, since $80N_{12}=48N_4+64N_0$ for the respective counts. At each such frequency $|\widehat e|\ge12$. Thus
$$
  a+4b'+9c=\sum e^2\ge12\cdot12^2/64=27.
$$
If $c=0$, this is impossible. Indeed $a\ge2$, $7a+12b'\le88$ give $b'\le6$, and $a+4b'\le(88+16b')/7<27$.

A site counted by $c$ has $|r|=1$. The seven other values there are odd with squares summing to 15, so one has magnitude three. Its channel has $D_t\ge o+8$, hence $o\le8$. Consider the four possibilities.

- At $o=2$, $D\le70$ and $D=7o+8c+12b'$ give $b'\le4$. The defects lie in a hyperplane.
- At $o=4$, the channel of energy at least 12 forces the sum of $O$ to vanish, so these four points form a plane. The bound $D\le88$ gives $b'\le4$. For $b'\le3$ the defects therefore lie in a hyperplane. Otherwise $b'=4,c=1$ and $m=14$. At each of the twelve or more frequencies with $|\widehat e|\ge12$, the character must agree, up to overall sign, with the signs of $e$ on all five sites with $|e|\ge2$. Even one mismatch there would cost at least four. Five points span affine dimension at least three, so at most eight frequencies can do this.
- At $o=6,8$, the channel of energy at least 14 rules out $p$ nonzero on the six-space. If $p$ is nonzero and vanishes there, four channels have energy four, whereas every channel has energy at least $o$ by common parity. Hence $p=0$, and the high energy forces zero quadratic part in $u$. The constant, linear and quadratic binary moments of $O$ therefore vanish. Its indicator has degree at most three in six variables, since these moments are sums of coefficients on supersets of the complementary index sets. A nonzero such function has weight at least eight. At weight eight the support is a three-flat. Indeed a hyperplane splitting it nontrivially must split it four against four by the minimum weight on five variables. Thus all nonconstant characters on the support have zero sum, so by Fourier inversion the support fills its affine span. This leaves $o=8$, and $b'\le2$ by the energy bound. Again the defects lie in a hyperplane.

The minimum weight used here follows by fixing the other variables around a highest monomial, giving odd weight on each remaining cube.

## Reducing to four variables

Use an affine relabeling of $x$ so that on one five-dimensional half $r$ equals $4s$ for a sign $s$, and on the other half equals $j$. Let $P=\widehat s$ and $J=\widehat j$. Paired transform values give
$$4|P|+|J|\le36.$$
Hence $|P|\le8$. Odd weight would imply peak at most six and, after translation and possible negation, values $2,-6$. Parseval forces 28 values $-6$ and four values 2, whose mean is not $\pm1$. Thus $P$ has values $0,\pm4,\pm8$. If magnitude four occurs, $P/4\bmod2$ is affine, and exactly sixteen such entries occur since constant one violates Parseval. There are then twelve entries of magnitude eight and four zeros. This gives
$$
 32(512-D)=\sum J^2\le16\cdot20^2+12\cdot4^2+4\cdot36^2=11776,
$$
contrary to $D\le96$. Hence $P$ has sixteen entries of magnitude eight and sixteen zeros. Since $J(0)=-4P(0)$, both are zero there.

The support indicator $P/8\bmod2$ is a balanced quadratic on five bits. Some direction in its polar radical flips its value, since otherwise it descends to a nondegenerate quadratic on a quotient and is unbalanced. Choose this as the last frequency coordinate. Write $A,B$ for the Walsh transforms of the two four-bit halves of $j$ in the corresponding dual coordinates. Then $A+B,A-B$ are the two values of $J$ in each pair. One of them has magnitude at most four and the other at most 36, so $|A|,|B|\le20$. At zero one value is zero, so $|A(0)|,|B(0)|\le2$. If $D>88$ the stronger bound $4|P|+|J|\le32$ gives $|A|,|B|\le16$ and zero at zero.

Take the half $v$ with smaller loss $D_v=\sum(16-v^2)$. Then $D_v\le44$, or in the stronger case $D_v\le48$. It suffices to rule out the indicated four-bit half.

## A four-bit rounding argument

Round $v$ to $4s$ for a sign $s$ and write $k=4-|v|$ pointwise, $E=\sum k$. Then $4E\le D_v$ since each site costs $k(8-k)$. From $|\widehat v(0)|\le2$ and $E\le12$, we have $|\sum s|\le 3.5$. This sum is even. If zero, $s$ is balanced. Otherwise negate both functions so that $\sum s=2$. Let $E_+,E_-$ be the sums of $k$ on the positive and negative sites of $s$, and let $j$ be the largest $k$ on the positive sites. We have $E_+-E_-\ge6$. Flipping the sign at such a site of loss $j$ makes the sign balanced, with new error $E+8-2j$.

For $D_v\le44$ we claim the balanced error is below 12, apart from one case. Initially $E\le11$. If the flip fails to give error below 12, then $E\ge4+2j$. Thus $j=4$ is impossible. If $j=2,3$, then $E_+\ge(E+6)/2$, so
$$
 D_v\ge(8-j)E_++4E_-\ge4E+(4-j)(E+6)/2>44.
$$
If $j=1$, at least six positive sites have $k=1$. They cost 42, leaving no other defects. In that case $v=4s-1_A$ for a six-set $A$. The original sign has sum two, hence Walsh magnitudes $2\bmod4$, all at most $(20+6)/4$. Parseval gives six of magnitude six. At each of these the indicator of $A$ must have Walsh magnitude at least four. Together with its value six at zero, this exceeds its total squared energy $16\cdot6$.

In the stronger case $D_v\le48$ with Walsh bound 16 and zero sum, the balanced error is below 16. Indeed $E\le12$ and if a flip is needed $E_+-E_-=8$. The case $j=1$ costs at least 56. At $j=2$ the positive sites cost at least 48 so $E=8$. For $j\ge3$ the balanced error is at most 14.

In either case we obtain a balanced four-bit sign of Walsh peak strictly below eight, since $20+12=16+16=32$ and the scale factor is four. Its Walsh coefficients are multiples of four and its zero coefficient vanishes. This contradicts Parseval. This proves the impossibility of (1).

Finally a balanced twelve-variable sign has peak divisible by four, hence at least 76. To attain 76, start with three-bit majority of peak four. For a balanced sign $s(x)$ on $m$ bits replace the $y=0$ slice of $(-1)^{x\cdot y}$ by $s(x)$. The resulting transform at $(u,v)$ is $2^m(-1)^{u\cdot v}-2^m[u=0]+\widehat s(u)$, so the sign is balanced and its peak is $2^m$ plus the old peak. Two iterations give peaks 12 and 76. The last change is inside a six-flat, contained in a nine-flat. Thus the claimed class maximum is attained.
