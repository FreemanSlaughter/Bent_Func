# Excluding index-only corrections for balanced rank-four parity

Continue with the notation and normalizations in weight768.md, but now take \(T=x_1x_2+x_3x_4+z\) with four bits \(x\), one bit \(z\), and six internal bits \(w\). Thus \(T\) has weight 1024 and rank four. A cell has fixed index \(a=(x,z)\) and all 64 internal values. Write \(A_i=\{T=i\}\), and write \(F,J\) as in weight768.md. Their common quartic part is the product of the four \(x\) bits, by the integer character expansion. In particular, both have degree four.

**Claim.** \(J\) cannot depend only on the five index bits. Consequently \(\operatorname{wt}(J)\ge256\). Indeed some derivative along an internal direction is nonzero. It has degree at most two, because the quartic leading product contains no internal variables. Its weight is at least 512, and at most twice that of \(J\).

Assume \(J\) is index-only. Write its density as \(p/16\) since a degree-four polynomial on five bits has even weight. Put \(d_0=\mathbb E d_X\), \(d_1=\mathbb E d_Z\), \(d=d_0+d_1\). As in largecells11.md let \(M\) be the number of nonzero normalized Fourier coefficients of \(X\), and let \(\rho=\mathbb E(rZ)\le2\). We have
\[
 d=4\mathbb E(\phi X)+2\rho-3,\qquad M=1024+4(d_1+1-2\rho).
\]
Thus
\[
 d\le\sqrt{2M}+2\rho-3\le\sqrt{2024+8d_1}+1,
 \qquad d_0+0.91d_1\le46.                                           \tag{1}
\]
Here Cauchy uses \(\mathbb E\phi^2=1/2\), the expression increases in \(\rho\), and the final inequality follows from \(\sqrt{2024}<45\) and the derivative bound \(4/\sqrt{2024}<0.09\). Since \(d_1\ge112\Pr[J=1]=7p\), this leaves \(1\le p\le7\).

## Cell geometry

Complete the hyperbolic pairs of the quadratic \(U\) in the internal bits by a linear shear in the index coordinates. In the resulting internal coordinates \(w=(u,v)\),
\[
 F=U+J=Q(u)+(Ba+c)\cdot v+P(a)+J(a),
\]
where \(Q\) has \(k\) hyperbolic pairs (and possibly linear terms), \(P\) is quadratic and \(B\) is a linear map of rank \(l\le 6-2k\). For the index points of \(A_0\) let \(m\) be the largest size of a fiber of \(B\). Let \(n_i\) be its nonempty fiber sizes on the index points of \(A_1\). Then
\[
 d_0\ge a_0:=28(1-2^{-k}m/16),\qquad
 d\le 1+2^{k+1}\sum_i B_*(n_i).                                    \tag{2}
\]
The first inequality counts the cost 112 on \(A_0\cap\{F=1\}\), using quadratic bias at most \(2^{-k}\) on at most \(m\) cells and zero on the others. For the second, use \(4\mathbb E(\phi X)\le2\|\widehat\phi\|_1\). The \(u\)-factor contributes \(2^k\). At fixed \(v\)-frequency, the index spectrum is the unnormalized character sum of \(n_i\) signs divided by 32. The unnormalized sum has parity \(n_i\) and mean square \(n_i\) over the 32 index frequencies. Its expected absolute value is bounded by
\[
 B_*(n)=b+\frac{n-b^2}{2b+2},
\]
where \(b\le\sqrt n\) is the largest nonnegative integer of parity \(n\), by the secant between \(b,b+2\).

For each of the 15 partitions of the active index graph \(z=1+x_1x_2+x_3x_4\) by parallel two-planes in the \(x\)-coordinates whose lifts are affine planes, write \(e_i\) for the rank of the projection \(B\) on the direction of its \(i\)th lifted plane. Define
\[
 g=\max_{\rm partitions}\frac14\sum_{i=1}^4 w_{k+e_i},
 \qquad (w_0,w_1,w_2,w_3,w_4)=(0,0,16,32,46)/256.
\]
These are lower bounds on the relative weight of an eight-bit polynomial with quartic part equal to the divided square of a form of rank \(2(k+e_i)\) or larger. For rank four use minimum distance. For rank six partition into four nondegenerate six-spaces and use the moment bound of eight points in each. For rank eight use the refined quartic lemma in the degree-nine analysis.

Put
\[
 a_1=\Pr[(X-2\phi)/8\text{ odd}\mid T=1],\qquad
 b_1=\Pr[J=0,\ (Z-r)/8\text{ odd}].
\]
Then
\[
 d_0\ge a_0+96a_1,\qquad d_1\ge7p+192b_1,\qquad
 a_1+b_1/\beta\ge g\quad(\beta=1-p/4>0).                            \tag{3}
\]
For the last inequality, take any of the active eight-flats consisting of four cells in a lifted plane. Choose a uniform translation \(t\) of \(Z\) as in weight768.md. With probability at least \(\beta\) all four translated cells avoid \(J\). On that event the sum modulo two of the two parity bits in (3) evaluated at the original and translated points, respectively, has quartic part the divided square of the polar form of \(F\) restricted to the eight-flat. To see this, the normalized \(C'=\gamma_t(X+Z(\cdot+t))\) has all integer terms of order at least four divisible by 16. On our flat it is the sum of \(2(-1)^{F+\ell_t}-1\) and eight times the signed sum of the two integer quotients in (3). Here \(F\) is quadratic since the index-only term restricts to two variables. The sign expansion gives the claimed quartic part, with no higher terms. Its underlying polar rank is at least \(2(k+e_i)\) by the \(k\) pairs and the \(e_i\) cross terms. Averaging conditionally, the second parity bit costs at most \(b_1/\beta\) in relative weight. Averaging the four eight-flats proves (3).

## Finite check and end cases

The accompanying check_index.py uses exact rational arithmetic and the Python standard library. It enumerates the subspaces of the five-bit dual in reduced row echelon form, since only the row space of \(B\) matters. It tests (1)–(3) for each allowed \(k,l,p\). More explicitly the lower bounds on \(d_0+c d_1\) for \(c=1,0.91\) are
\[
 a_0+7cp+192\min(1/2,c\max(0,1-p/4))\,g.
\]
The only survivors have \(p=1\). Their data are given below, with exponents on fiber sizes denoting repetitions.

| k | l | m | active sizes | g |
|---|---|---|---|---|
| 0 | 0 | 16 | 16 | 0 |
| 1 | 4 | 1 | 1^16 | 1/8 |
| 1 | 4 | 2 | 1^8, 2^4 | 1/8 |
| 2 | 1 | 8 | 8, 8 | 1/8 |
| 2 | 1 | 10 | 6, 10 | 7/64 |
| 3 | 0 | 16 | 16 | 1/8 |

The two index points of \(J\) differ precisely by the \(z\)-direction, by extracting its quartic coefficients (its sole quartic monomial omits \(z\)). Thus \(J\) is a point indicator in \(x\). On either graph \(T=i\), the weight of \(P+J\) as a function of the four \(x\)-bits is odd, since substitution into \(P\) gives degree at most three.

* For \(k=l=0\), a nonzero internal linear term already gives \(d_0\ge28\). Otherwise the odd weight on the zero graph implies \(d_0\ge112/32\). Both contradict \(d\le9\) and \(d_1\ge7\).
* For \(k=1,l=4\), every Fourier coefficient of \(\phi\) has absolute value at most \(1/64\) except for at most 256 at magnitude \(1/32\). Indeed there are at most four fibers of size two, each giving \(4\cdot16\) doubled entries. Thus \(4\mathbb E(\phi X)\le M/32+8\), giving \(d_0+(7/8)d_1\le40.625\). But (3) gives at least \(26.25+12+49/8>40.625\).
* For \(k=2,l=1\), both index fibers have xor zero: membership on the graph is quadratic in \(x\), and multiplying that indicator by the graph coordinate \(z\) gives degree at most three, using \(z^2=z\). Each of the two character sums has constant residue modulo four. The residues differ since the total number of minus signs is odd. For a fiber of size \(n\), the mean absolute value is at most \(n/4\) in residue zero and \(2+(n-4)/8\) in residue two. These bounds sum to at most \(19/4\) in either case, giving \(d\le39\), whereas (3) gives at least \(329/8\).
* For \(k=3,l=0\), every normalized Fourier magnitude of \(\phi\) is \(t/128\) for a positive odd integer \(t\). Indeed the index sum is twice an odd integer by the same xor and parity argument, and the six-bit quadratic is bent. Thus \(\sum t^2=8192\). On the \(M\) frequencies used by \(X\) apply \(4t\le t^2+3\), with \(t^2\ge1\) elsewhere, to get \(4\mathbb E(\phi X)\le24+M/64\). This gives \(d_0+(15/16)d_1\le40.8125\), whereas (3) gives at least \(24.5+12+105/16\).

All cases contradict the hypotheses, proving the claim.
