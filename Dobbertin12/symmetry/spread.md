# Nine slices on a 3-spread in dimension twelve

**Proposition.** Let \(U,V\) be six-dimensional binary spaces and \(L_1,\ldots,L_9\) three-dimensional linear subspaces of \(U\) partitioning \(U\setminus\{0\}\) by their nonzero parts. Let a Boolean function on \(U\times V\) take the value \(f_i(y)\) on each \((L_i\setminus\{0\})\times V\), independently of the first coordinate. Suppose each of the nine slices is either bent or differs from a bent function at exactly one point. The function at \(x=0\) is arbitrary. If any Walsh coefficient vanishes, the Walsh peak is at least 76.

## Slice constraints

Suppose the peak is at most 72. Denote the six-variable Walsh spectra of the nine slices by \(D_i\), and the spectrum of the origin slice by \(B\). Order the slices so that the first \(m\) are the perturbed ones. We have
\[
 D_i=8e_i+2\delta_i\ (i\le m),\qquad D_i=8e_i\ (m<i\le9),
\]
where the \(e_i\) are bent signs and each \(\delta_i\) is a character times a constant sign. Fix a frequency \(v\) on \(V\), and put
\[
 A=\sum_{i=1}^m\delta_i,\qquad E=\sum_{i=1}^9 e_i,\qquad
 S=\sum_i D_i=8E+2A,\qquad c=B-S.
\]
The Walsh values above \(v\) are \(c+8S\) at first frequency zero and \(c+8D_i\) elsewhere. Indeed, the orthogonal subspaces \(L_i^\perp\) also form a spread.

All Walsh values are multiples of 4, because a zero coefficient allows translation to a balanced function. Hence \(4\mid c\). We have \(|c|\le24\), since \(c>24\) forces all \(D_i\le-6\), whence \(S\le-54\), contradicting \(|B+7S|\le72\). The case \(c<-24\) follows by negation. It follows that \(|S|\le12\), and a zero Walsh value is possible only at \(c+8S=0\).

## The cases with six or more perturbed slices

Write \(h\) for the number of perturbed slices with \(|D_i|=10\) and \(z=1_{c+8S=0}\). At each frequency the following inequalities hold in the respective cases.

| \(m\) | Inequality |
|---|---|
| 6 | \(34AB+3B^2+512h\le1280\) |
| 7 | \(7AB+B^2+64h\le162\) |
| 9 | \(144h-AS+208z\le486\) |

These small integer inequalities can be checked by substitution. List the first \(m\) entries in nondecreasing order from \(-10,-6,6,10\) and the remaining entries in nondecreasing order from \(-8,8\). Each \(D_i=-6,10\) contributes +1 to \(A\), and each \(D_i=-10,6\) contributes −1. Take multiples of four \(c\) between −24 and 24, retaining \(|B|\le64\), \(|c+8S|\le72\), and \(|c+8D_i|\le72\). This leaves 74, 78 and 86 patterns, respectively. The short file `spreadcheck.py` checks every inequality with integer arithmetic.

Average over the 64 frequencies. By Parseval, \(\mathbb E[B^2]=64\), and each perturbed slice has \(|D_i|=10\) at 28 frequencies, so \(\mathbb E[h]=7m/16\). Since the \(\delta_i\) are signed characters, inversion gives \(|\mathbb E[AB]|\le m\) and \(|\mathbb E[AS]|\le9m\). For \(m=6,7\) the mean left sides are therefore at least 1332 and 211, respectively. For \(m=9\) the mean is at least \(486+208\mathbb E[z]\), with \(\mathbb E[z]>0\) by the assumed zero. All are contradictions.

If \(m=8\), a zero requires \(S=c=0\), since \(S\) is divisible by 4 and \(|c|\le24\). At \(c=0\) all eight perturbed entries have magnitude 6, and their sum cannot cancel the remaining entry of magnitude 8.

## The cases with at most five perturbed slices

For \(c>8\) all unperturbed entries are \(-8\), and all others are at most 6. If \(m\le4\), this gives \(S\le-16\), impossible. If \(m=5\), any perturbed entry below 6 would give \(S\le-14\), again impossible. The analogous statements for \(c<-8\) follow by negation. Hence any entry of magnitude 10 forces \(|c|=8\).

For \(m\le4\), at a zero we have \(S=c=0\) since \(S\) is even and \(|c|\le8\). Thus \(8E+2A=0\), forcing \(|A|=4\) since \(E\) is odd. This excludes \(m<4\). For \(m=5\), the zero requires \(|S|=2\) and \(|c|=16\), since \(S\equiv2\pmod4\). The preceding paragraph then shows that all perturbed entries are equal to 6 or all equal to −6. In both remaining cases the \(\delta_i\) have a common sign at the zero.

Translate frequencies so this position is \(v=0\), negate all signs if necessary, and multiply all spectra by a common character. These operations preserve the hypotheses and allow \(\delta_i(0)=1\) for every perturbed slice and \(\delta_1\equiv1\).

In fact \(8\mid c(v)\) everywhere. Walsh values of a Boolean function on at least three bits with one zero are divisible by 4, and their quotients by 4 modulo 2 are affine, by expanding Walsh characters as products of \(1-2v_j y_j\). Thus \(c/4\bmod 2\) is affine. If nonzero, on a five-flat \(|c|\ne8\), forcing \(|D_i|=6\) for every \(i\le m\), so \(e_i=-\delta_i\) throughout that flat. A bent sign on six bits cannot agree with an affine sign on a flat of dimension greater than three. This follows by summing its flat spectrum over the orthogonal space.

## A common quadratic phase

Write \(Q=c/8\bmod2\), so \(Q(0)=0\). This is also the parity of \(W(0,v)/8\). It is a polynomial of degree at most two. Indeed, in the character expansion of \(W(0,v)\), every multilinear coefficient is divisible by 8 by finite differences. Terms of degree at least three are divisible by 16, because three independent linear equations on twelve bits have an even number of solutions.

On \(Z=\{Q=0\}\) we have \(16\mid c\), so \(|c|\ne8\), which forces \(e_i=-\delta_i\) for \(i\le m\). Put \(b_i=-e_i\delta_i\). These are bent signs with sum 8, since
\(\sum_v D_i(v)^2=4096=\sum_v(8e_i(v)+2\delta_i(v))^2\).
Each is +1 on \(Z\).

If the rank of the polar form of \(Q\) is \(2j\), then the sign \(q=(-1)^Q\) has \(2^{2j}\) nonzero Walsh values of magnitude \(2^{6-j}\). This follows by writing the quadratic in symplectic coordinates, with each paired product contributing a flat two-bit spectrum. Consequently
\[
 2|Z|-8=\sum_v b_i(v)q(v)\le8\cdot 2^j
\]
by Walsh inversion. For \(j=0,1,2\), the minimum possible \(|Z|\) is respectively 32, 16, 24, contradicting this inequality. Thus \(q\) is bent and \(|Z|\) is 36 or 28.

Let \(T_i\) be the set where \(b_i\ne q\). If \(|Z|=36\) these sets are empty. Otherwise each \(T_i\) has eight points, all in \(\{Q=1\}\), and is an affine three-flat. To see the latter, \(b_i-q=2\,1_{T_i}\), whose Walsh coefficients are 0 or \(\pm16\). Hence \(1_{T_i}\) has eight nonzero coefficients by Parseval, each of magnitude 8. Their characters are constant on \(T_i\), and their span has dimension at least three. This confines \(T_i\) to a flat of dimension at most three.

## Excluding distinct characters

If all the \(\delta_i\) coincide then \(A=m\) everywhere. For \(m=4\), as \(E\) is odd and \(|S|\le12\), this gives \(S=0\), whence \(|B|=|c|\le8\). This contradicts \(B(0)=0\) and Parseval. For \(m=5\), it gives \(E=-1\) everywhere. Yet nine bent signs on six bits cannot sum to a constant −1. Their total sum over all frequencies is eight times an odd integer, whereas the constant has sum −64. So take distinct \(\delta_i,\delta_j\). On the hyperplane \(F_{ij}\) where they differ, every point with \(Q=1\) belongs to \(T_i\cup T_j\). Otherwise both \(D_i=10\delta_i\) and \(D_j=10\delta_j\) occur, forcing opposite values of \(c\) by the peak bound.

A bent sign is nonconstant on every five-flat. Thus \(|Z|=28\), and \(\{Q=1\}\) has 36 points. Its intersection with \(F_{ij}\) has size 16 or 20 by the Walsh spectrum of \(q\). It follows that for every distinct pair of characters the intersection is exactly the disjoint union of their two eight-point sets \(T_i,T_j\).

This is impossible. Let \(D\) be the direction of \(F_{ij}\) and \(M\) that of \(T_i\). For the nonsingular polar form of \(Q\), the subspace \(M\) is totally isotropic of dimension three because \(Q\) is constant on \(T_i\). Hence \(D^\perp\subseteq M^\perp=M\subset D\). Taking the nonzero \(a\in D^\perp\), the derivative \(Q(v+a)+Q(v)\) is constant on \(F_{ij}\), and zero on \(T_i\). The restriction of \(Q\) therefore descends to the four-dimensional quotient of \(F_{ij}\) by \(\langle a\rangle\), where its polar form is nonsingular. This quotient quadratic is bent, so the restriction cannot be balanced. Yet precisely 16 of the 32 points in \(F_{ij}\) satisfy \(Q=1\), a contradiction.
