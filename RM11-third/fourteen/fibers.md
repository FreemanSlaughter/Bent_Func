# Fourteen exceptional points

**Computer-assisted proposition.** At $m=32$ in the odd hyperplane case, the fourteen-point model of class sizes $(3,3,3,5)$ without a value $y=13$ is impossible.

We use the earlier hyperplane count table, nine-flat theorem, cubic moment identity and classification of fourteen points. The argument needs no higher moments. In the notation of those results, $|U|=32$ and
$$
 Z(x)=-2y(x)=\sum_{u\in U}\chi(u+x),\qquad \chi=(-1)^q.
$$
On $E$ the value of $Z$ is 14. Elsewhere the allowed values are $-18,-10,-2,6,22$, with $-18$ occurring nine times and 22 once. Each affine hyperplane cuts out between eight and 24 points of $U$.

## Coordinates and a small budget

Take the direct sum of the even subsets of four disjoint sets of sizes $3,3,3,5$. Addition is symmetric difference. Give the space the quadratic form $q(u)=|u|/2\bmod 2$ with polar form the binary dot product. Each summand is nondegenerate since its length is odd. The sign sums are $-2,-2,-2,-4$, so the whole form is hyperbolic by the classification of binary quadratic forms.

In each summand take all complements of singletons, with the other summands zero, as the points of $E$. In each summand the sum of those points is zero and the sum of their outer products is $I+\mathbf1\mathbf1^t$, the identity on the even subspace. Thus the required second moments hold in symplectic coordinates. The affine dependencies are the unions of evenly many complete classes. The classification and symplectic covariance from the fourteen-point argument therefore allow this choice. Also $q$ is constant in each class, whence $d=\sum_E q(e)e=0$. The binary moments of $U$ and $E$ through degree three agree.

For $u=(a,v)$ let $i$ count the nonzero components of $a$ among the three triples, and put $j=|v|/2$ on the five-set. Write $s=(-1)^{i+j}$. The sum of $\chi(u+x)$ over the nine triple points is $s(4i-9)$, since a zero component gives factor $-3$ and a nonzero one gives 1. The remaining five points contribute $s(5-4j)$. Thus the total $4s(i-j-1)$ is at most $6-2s$. For $z=Z(0)$ this implies
$$
 196\le192-2z,\qquad z\in\{-2,-10,-18\}.
$$
Subtracting the actual contribution from its bound and dividing by eight gives the following costs, with rows $i=0,1,2,3$ and columns $j=0,1,2$.
$$
 \begin{pmatrix}1&0&2\\1&1&0\\0&1&1\\2&0&1\end{pmatrix},
 \qquad \text{total cost}=(-2-z)/4.
$$
In particular at most four sites have $i-j\notin\{-1,2\}$.

## Projection to the five-set

Let $P(v)$ sum $s$ over the fiber with last component $v$. Then
$$
 Z(0,x)=\sum_v h(x,v)P(v),\qquad h(x,v)=\chi(v)\chi(v+x).
$$
Here $\chi$ on the last summand means its restriction. The columns of $h$ are orthogonal with squared length 16, by character orthogonality. The checker fills in the ten unknown values on the two-subsets, allowing at most one 22, and inverts by $h^t/16$. It tests integrality and $\sum|P(v)|\le32$. Modulo two the projection agrees with the parity profile of $E$ or its complement. Indeed their difference annihilates all monomials through degree three on four bits, a space of codimension one. The profile of $E$ is odd at zero and all four-subsets, even elsewhere.

Up to permutations of the five labels this leaves 471 margins. For each, enumerate four counts $n_i(v)$ per fiber, subject to the signed sum $P(v)$, the capacities $1,9,27,27$, size 32, the total cost and the required sum 126 on the triple points. Apply these further tests.

* Each cut by a nonzero linear functional of $v$ has size between eight and 24. For a functional summing two original bits, size eight requires a shared point with $E$ on the cut. Otherwise the symmetric difference of the cut sets would have size ten and vanishing binary moments through degree two. Its affine evaluation rows would be self-orthogonal, putting the ten points on a flat of dimension at most four. In a four-flat their complement of size six would still annihilate degree two, impossible by the minimum distance eight of the dual of $RM(2,4)$.
* Group shifts by last component $x$ and number $t$ of nonzero triples. For a site of type $(i,v)$ its contribution to the group sum is $s h(x,v)$ times the coefficient of $X^t$ in $(1-3X)^{3-i}(1+X)^i$. Outside the six groups forming $E$, a sum $S$ over $N$ shifts is at least $-18N$ and congruent to $6N$ modulo eight. It needs at least $\max(0,\lceil(S-6N)/16\rceil)$ values 22 and at least $\max(0,(-10N-S)/8)$ values $-18$. Sum these requirements over the disjoint groups.
* In the three triples there are nine cuts by pairs of bits. The same size-eight condition applies as above. Each shared triple point can account for two such cuts. Summing gives $2\sum_{i,v}i n_i(v)\ge90-4n_1(0)$.

## Completing the mixed moments

Represent each triple component by two bits, so its three nonzero values are $1,2,3$. Define
$$
 M(v)=\bigoplus_{(a,v)\in U}a .
$$
Each bit of this map annihilates every polynomial of degree at most two in $v$, by cubic moments and the form of $E$. Hence $M$ is affine, by duality on four bits. A subset dynamic program on the 64 choices of $a$ records which sums are attainable for each count vector. Attainability depends only on the number of nonzero components of the sum by the symmetries of the triples.

The checker extends an affine map one independent argument at a time. On each extension the existing domain doubles, and every forced value must be attainable. The argument order depends only on the counts. Under independent permutations of the nonzero labels we can give new labels in order $3,2,1$ on first appearance in each component. Sorting the three component sequences in descending lexicographic order then fixes their permutation. These conventions also justify trying just four possibilities for the first value.

Let $T(a)$ consist of the twelve products of individual bits from distinct triples. Cubic moments require
$$
 \bigoplus_{(a,v)\in U}v\otimes T(a)=0.
$$
Only sites with $i\ge2$ matter. When a fiber has just one such site and no site with $i=1$, its contribution is $v\otimes T(M(v))$. The preliminary test reduces the first factor modulo the span of the $v$ of the other contributing fibers. The sum must already vanish in this quotient.

For every remaining map the checker verifies that each nonzero fiber has at most four sites with $i\ge2$. It tries every subset of these sites of the given counts whose sum can be completed to $M(v)$ by the required number of sites with $i=1$. Sites with $i=0$ add zero. During recursion, whenever a linear functional takes value one on the current $v$ and vanishes on every later one, contracting the displayed equation forces the current sum of $T$. Backward elimination supplies such functionals.

Finally the eight products taking one bit from each triple must sum to zero. For each pair of triples the $3\times3$ table counting joint nonzero values must have constant parity across all entries. In fact multiplying the degree-two indicator of a fixed nonzero value by a linear functional selecting two of the other triple's values shows equality of the corresponding parities. Apply this in both directions.

At $v=0$ enumerate the sites with $i=3$, at most two by the cost bound. This finishes the eight products. Each remaining site with $i=2$ toggles exactly one table entry, and each entry identifies a unique possible site. Trying the eight choices of constant table parities therefore determines those sites completely. Test their count and whether the sum can still be completed to $M(0)$.

## Reproduction

Run `g++ -O3 -std=c++20 fibers.cpp -o fibers && ./fibers` with assertions enabled. All tests are integral. The affine column counts maps per profile after the preliminary tensor test and triple symmetries.

| $z$ | Margins | Profiles | After five-set cuts | After shift sums | After triple cuts | Affine | Survivors |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $-2$ | 246 | 1,520 | 868 | 681 | 680 | 34 | 0 |
| $-10$ | 165 | 235,267 | 148,234 | 97,834 | 72,781 | 1,257 | 0 |
| $-18$ | 60 | 1,138,128 | 595,846 | 275,350 | 157,241 | 54 | 0 |

No assignment passes these necessary conditions, proving the proposition.
