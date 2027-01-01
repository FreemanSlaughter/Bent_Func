# An obstruction from diagonal symmetries over the field of order 64

Let \(K=\mathbb F_{64}\) and \(\chi(t)=(-1)^{\operatorname{Tr}_{K/\mathbb F_2}(t)}\). For a sign function \(f:K^2\to\{\pm1\}\), write
\[
 W(u,v)=\sum_{x,y\in K}f(x,y)\chi(ux+vy).
\]

**Proposition.** Suppose that, for some integer \(k\),
\[
 f(ax,a^k y)=f(x,y)\qquad(a\in K^\times).
\]
If any Walsh coefficient vanishes, then \(\max |W|\ge76\). In particular, the corresponding Boolean function cannot become balanced with nonlinearity 2012 by affine addition or an invertible affine change of variables.

The proof uses the accompanying short finite verification in `diagproof.py`. Run it in standard Python 3.10 or later with assertions enabled. It uses no external data. The script checks small matrices and auxiliary cases, without enumerating all invariant functions.

## Orbit congruences

Assume that a Walsh coefficient is zero and all have magnitude at most 72. Reduce \(k\) modulo 63 and put \(d=\gcd(k,63)\). Replacing \(k\) by \(2k\) modulo 63 amounts to squaring the second coordinate, an invertible binary linear map.

If \(k=0\), all slices \(f(x,\cdot)\) for \(x\ne0\) are the same. Let \(D,B\) denote the Walsh transforms of \(f(1,\cdot), f(0,\cdot)\), respectively. Since \(W(0,v)=B(v)+63D(v)\), we have \(|D(v)|\le2\) for every \(v\), contrary to Parseval.

For all remaining \(k\), the orbits consist of the origin, the nonzero first axis, the 63 sets \(y=t x^k,\ x\ne0,\ t\ne0\), and the \(d\) cosets of the group of \(k\)th powers on the nonzero second axis. The matrix of character sums over these orbits has the following congruence property.

* If \(d=3,9\), or if \(d=1\) and \(k\not\equiv-2^i\bmod63\), all Walsh values are congruent modulo 16.
* Otherwise, all Walsh values are congruent modulo 8.

Here is the direct test used by the script. Let \(R_{u,v}\) be a row of the matrix of orbit sums. The sum of its entries is 0 or 4096. For the stated modulus \(M\), check that each entry of \(R_{u,v}-R_{0,0}\) is divisible by \(M/2\). Multiplication by a column of signs preserves the congruence modulo \(M\), since each sign differs from 1 by an even integer. It suffices to take \(u=0,1\) by invariance. All field computations use a root of \(X^6+X+1\) as generator.

Since some Walsh value is zero, in the first case all are divisible by 16. The peak bound then forces every magnitude to be at most 64. This contradicts Parseval in the presence of a zero coefficient.

## The nonunit cases \(d=7,21\)

Use \(B,D\) as defined above. Again \(|D(0)|\le2\), by \(W(0,0)=B(0)+63D(0)\). Fix \(v\ne0\). Write \(m=63/d\), and let \(D_1,\ldots,D_m\) be the values \(D(vt)\) over the group of \(k\)th powers \(t\). Set \(S=\sum_j D_j\). Then
\[
 W(0,v)=B(v)+dS,\qquad
 W(u,v)=B(v)-(d/7)S+8D_j\quad(u\ne0),
\]
where every index occurs. Indeed, on the \(m\) cosets of the kernel of the \(k\)th power map, the sums of \(\chi\) are \(8-d/7\) on the kernel and \(-d/7\) on the others, as checked in the script. Multiplying by \(u\ne0\) permutes the cosets.

Put \(c=B(v)-(d/7)S\). The congruence gives \(8\mid c\). All \(D_j\) are even and mutually congruent modulo 4 since they are Walsh values of one six-variable Boolean function. The following small computation bounds \(E=\sum_j D_j^2\).

| \(d\) | \(m\) | Maximum allowed \(E\) |
|---|---|---|
| 7 | 9 | 580 |
| 21 | 3 | 176 |

To reproduce the bounds, take even \(B\) from \(-64\) through 64 and integers \(S\) with \(|B+dS|\le72\). For each such pair with \(8\mid c\), enumerate sorted \(m\)-tuples of one even residue modulo 4 satisfying \(|c+8D_j|\le72\) and \(\sum D_j=S\). The two bounds each give
\[
 4096=\sum_v D(v)^2\le4+d\max E<4096,
\]
by partitioning \(K^\times\) into the \(d\) cosets of the \(k\)th powers.

## The inverse action

It remains to consider \(k=-1\) modulo 63. Normalize \(f(0,0)=1\). Write \(X,Y\) for the signs on the two nonzero axes, \(\sigma(t)\) for the sign at \(xy=t\ne0\), and \(S=X+Y+\sum_{t\ne0}\sigma(t)\). Then \(W(0,0)=1+63S\), hence \(S=\pm1\). The axis coefficients are \(1-S+64X\) and \(1-S+64Y\). For \(u,v\ne0\), putting \(h=uv\), we obtain
\[
 W(u,v)=1-S+\sum_{t\ne0}\sigma(t)L(ht),\qquad
 L(j)=1+\sum_{x\ne0}\chi(x+j/x).
\]
The congruence modulo 8 and the zero coefficient imply \(S=1\). Thus on both axes, including the origin, all magnitudes are 64. Put \(z(h)=W(u,v)/8\) at \(uv=h\ne0\). Parseval, with each \(h\ne0\) occurring 63 times, gives
\[
 \sum_{h\ne0}z(h)^2=63\cdot64.
\]

Set \(R(t)=L(t)/4\) and \(R(0)=0\). The integrality is checked directly. Since \(\sum_{j\ne0}L(j)=64\), we have
\[
 z(h)=8-\sum_{\sigma(t)=-1} R(th).
\]
The script verifies the following facts about the integer span of the 63 rows \(R(t\,\cdot)\). Their reductions modulo 2 give exactly the nonzero linear forms on \(K\). For any integer combination divisible pointwise by 2, dividing by 2 and reducing modulo 2 gives a linear form. For any combination divisible pointwise by 4, dividing by 4 and reducing modulo 2 gives a polynomial of degree at most 2. The corresponding binary ranks are 6, 6, and 21.

For clarity, each step of the calculation reduces generators by integral row subtraction to leave independent odd pivots modulo 2 and even rows. An even combination must take even coefficients on those pivots. Consequently the generators of the next divided span are precisely the pivot rows together with the halved even rows. This establishes the checks for all integer combinations.

If \(z\) is everywhere even, the peak is at most 64, which is impossible. Otherwise rescale \(h\) so that \(z(h)\equiv R(h)\pmod2\). Applying the next two checks successively gives
\[
 z(h)\equiv R(h)+2R(bh)+4Q(h)\pmod8
\]
for some \(b\in K\) and a binary quadratic polynomial \(Q\) of degree at most 2. The constant 8 in \(z\) is irrelevant modulo 8.

Let \(A=\{h:R(h)\text{ is odd}\}\), an affine hyperplane with 32 points, stable under \(h\mapsto h+1\). For each of the 64 choices of \(b\), the script makes two final checks.

1. At least 12 nonzero \(h\) satisfy \(R(h)+2R(bh)\equiv2\pmod4\). The possible counts 12, 16 and 20 occur for 20, 32 and 12 choices, respectively.
2. For \(h\in A\) set \(g(h)=1\) if \(R(h)+2R(bh)\equiv\pm3\pmod8\), and 0 otherwise. The derivative \(g(h)+g(h+1)\) on \(A\) has degree exactly 2, by a binary Möbius transform on five coordinates.

The same derivative of \(g+Q\) still has degree 2, hence weight at least 8 by the minimum distance of \(RM(2,5)\). Thus \(g+Q\) has weight at least 4. Its ones correspond to \(z(h)\equiv\pm3\pmod8\), which forces \(|z(h)|\le5\) under the bound \(|z|\le9\). The other odd entries have magnitude at most 9. The even entries have magnitude at most 8, and at least 12 have magnitude at most 6 by the first check. Consequently
\[
 \sum_{h\ne0}(z(h)^2-64)
 \le 32(81-64)-4(81-25)-12(64-36)=-16.
\]
This contradicts Parseval and proves the proposition.

