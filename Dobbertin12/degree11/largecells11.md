# Large quadratic cell ranks in the weight-1536 case

Continue with [the rank-two analysis](ranktwo11.md) for \(T=x+y+xy\). Suppose \(F\) is quadratic with polar rank \(2k=6\) or 8 on the nine-dimensional cell direction. We exclude rank six, and rank eight when at least one of the two index bits couples to the one-dimensional radical.

Use \(N=2048\) and let angle brackets denote uniform averages. By completing hyperbolic pairs, the nine cell coordinates can be written as \(u,w\) of lengths \(2k,9-2k\) with
\[
 F=Q(u)+(\lambda_0+x\lambda_1+y\lambda_2)\cdot w+q(x,y),
\]
where \(Q\) is nonsingular quadratic. This follows by a linear shear of \(u\) by a linear function of \((x,y)\) to remove the cross terms with \(u\). Write \(l=\operatorname{rank}(\lambda_1,\lambda_2)\), \(D=\{T=0,F=1\}\), \(\delta=|D|/N\). For \(k=3\) the sizes of \(D\) are 224, 256 or 288, and for \(k=4\) they are 240, 256 or 272.

## Fourier budget

Use normalized Fourier coefficients. Write those of \(X,Z\) as \(s/2,v/2\), where the ternary masks \(s,v\) have disjoint complementary supports. Let \(d_0=\langle d_X\rangle,d_1=\langle d_Z\rangle\), \(d=d_0+d_1\), and \(\rho=\langle rZ\rangle\le1\). Then
\[
 d=4\langle\phi X\rangle+2\rho-4,\qquad
 M:=|\operatorname{supp}s|=1024+4(d_1+1-2\rho).
\]
The three nonzero cells of \(\phi=T(-1)^F\) have \(w\)-frequencies \(\lambda_0+x\lambda_1+y\lambda_2\). Each contributes Fourier magnitude \(1/(4\cdot 2^k)\) on all index and \(u\)-frequencies at that \(w\)-frequency. If two cells share a frequency their sum doubles on half those positions and vanishes elsewhere. If all three share one, the absolute sum is \(3\cdot2^{k-1}\), by the four-point transform of three signs and a zero.

* For \(k=3,l\le1\), the absolute sum is at most 16, so \(d\le30\).
* For \(k=3,l=2\), the nonzero absolute coefficients are \(1/32\) at 768 positions. With \(e\) the sum there of \(1-s\operatorname{sgn}(\widehat\phi)\), we get \(d\le46-e/16\).
* For \(k=4,l=1\), the nonzero magnitudes are \(1/32\) at 512 positions and \(1/64\) at 1024. Define \(e\) as the same discrepancy on the first 512. Bounding all remaining contributions at the smaller magnitude gives \(4\langle\phi X\rangle\le16+M/32-e/32\). Hence
\[
 d\le 45.875+d_1/8-e/32.
\]

The first case follows immediately after excluding \(J\ne0\) there. A nonzero quadratic \(J\) costs at least 28, while \(D\) costs at least 12.25, impossible. Also \(J'=(Z-r)/8\bmod2\) is then quartic or lower. Put
\[
 P=(X-2T-4F)/8+TF\bmod2,\quad B=P+J',\quad B'=B+1_D.
\]
The leading degree-four forms of \(B,B'\) are the divided squares of the polar forms of \(F+T,F\), respectively. Indeed \(X+Z=C\) has order-four coefficients divisible by 16, \(2T+r=1\), and lifting the quadratic \(F\) to integers contributes the divided square as in the linear proof. The extra term \(TF\) supplies the mixed product, since the divided square of \(T\) is zero. On each of the three nonzero cells \(B\) therefore has leading quartic of rank-six type and weight at least 64, by the six-variable moment argument. Every one there costs at least 192, from \(P\) or \(J'\). This gives \(d\ge12.25+18>30\).

In the two remaining cases \(k=3,l=2\) and \(k=4,l=1\), both polar forms have rank ten on the full space, from the \(l\) independent cross terms and the \(k\) paired products. We use the quartic bounds of [the lifting argument](../lift/reduction.md): a polynomial with divided-square leading part of polar rank ten has weight at least 232 on ten bits, hence at least 464 on eleven. On any ten-flat in eleven bits the restricted rank is at least eight, giving at least \(4\cdot44=176\) ones.

## Removing both odd-half corrections

First \(J=F+U\) is quadratic. If nonzero with weight at least \(3N/8\), then \(d_1\ge42\) and \(d_0\ge12.25\), impossible. The remaining nonzero possibility is the indicator of a nine-flat, of rank two. In this case replace \(J'\) temporarily by \((Z-r-4J)/8\bmod2\) in \(B,B'\). Their leading forms are unchanged because the divided square of \(J\) vanishes. The complement of the nine-flat of \(J\) is the union of three parallel nine-flats. Taking all pairwise unions shows that \(B,B'\) each have at least \(3\cdot176/2=264\) ones there. Their sum as ordinary weights counts at most \(|D|\) on \(D\), so at least \(264-|D|/2\) ones of \(B\) are outside \(D\) and the support of \(J\), costing at least 192 each. In addition \(d_1\ge28\) from \(J\) alone. More precisely,
\[
 d_0+\tfrac78d_1\ge
 \frac{112|D|+\tfrac78\cdot192(264-|D|/2)}N+\tfrac78\cdot28>46,
\]
contradicting both budgets.

Thus \(J=0\). Restore \(J'=(Z-r)/8\bmod2\), and write
\[
 p=\operatorname{wt}(P\text{ off }D)/N,\quad j=\operatorname{wt}(J')/N,\quad
 b=|\{Z=r\}|/N .
\]
Then \(d_1=192j+256b\). The two quartic bounds yield \(p+j\ge464/N-\delta/2\).

For each translation \(t\) replace \(Z(a)\) by \(Z(a+t)\) and multiply both spectra by \(\gamma=r(a)r(a+t)\), as in the rank-two proof. The new \(F\) differs by \(T\ell\), where \((-1)^\ell=\gamma\) depends only on the two index bits. It remains quadratic with the same coupling. The set \(D\) is unchanged, and off \(D\) the parity \(P\) is unchanged, because there it is \((X-2\phi)/8\bmod2\) and the numerator only changes sign. The bit \(J'\) is translated. Each new \(B,B'\) still has the stated quartic bound. Averaging their sum of weights over \(t\) gives
\[
 p+j\ge464/N-\delta/2+(\delta+2p)j .
\]
Indeed on \(D\) their combined weight counts exactly one, and outside \(D\) the probability of their common value being one is \(P+j-2Pj\).

Now \(d\ge112\delta+192(p+j)+256b+256/N\), where the last term is from \(X(0)=0\). In particular
\[
 d_0+\tfrac78 d_1\ge
 43.5+16\delta+1/8+192(\delta+2p-1/8)j+224b.       \tag{4}
\]
If \(J'\ne0\), then \(j\ge1/16\). If \(p>0\), we also have \(p\ge1/64\): on a nonzero index cell this follows by the degree-four minimum distance on nine bits. If \(P\) is supported on the zero cell it equals that cell's indicator times a quadratic, and multiplying the latter by \(1+F\) there gives a polynomial of degree at most four supported exactly off \(D\) within that cell.

For \(k=3\) use the stronger estimate for \(d\) itself, with coefficient \(192(\delta+2p)\) in (4). Even if \(p=0\), this gives \(d\ge43.5+16\cdot7/64+1/8+192(7/64)/16>46\). For \(k=4,p>0\), we have \(\delta\ge15/128\) and \(p+j\ge328/2048\). If \(p\ge1/32\), then \(192(\delta+2p-1/8)j\ge192(7/128)/16>3/8\). Otherwise \(j>328/2048-1/32\) and this term exceeds \(192(3/128)(328/2048-1/32)>3/8\). This contradicts (4) and the budget \(45.875\).

For \(k=4,p=0\), \(P\) on the zero cell is a quadratic supported on \(F=1\), hence is zero or equals \(F\). Indeed the leading quadratic part wedges to zero with the rank-eight form of \(F\). In a basis of paired products this forces every cross coefficient to vanish (inspect its product with a disjoint pair) and all paired coefficients to agree. After subtracting a multiple of \(F\), an affine function vanishing on \(F=0\) remains. It must vanish identically, since a rank-eight quadratic is nonconstant on every hyperplane. Therefore one of \(B,B'\) equals \(J'\), giving \(j\ge464/N\), impossible as \(112\delta+(7/8)\cdot192j>45.875\).

We have proved \(J'=0\). Hence \(B=P\) and \(d_1=256b\). If \(b>0\), the degree-five indicator \(1+(Z-r)/16\bmod2\) gives \(b\ge1/32\), contradicting (4). Thus \(d_1=0\).

## Radical invariance and the final discrepancy

We now have
\[
 d_0\ge43.5+16\delta+1/8.
\]
Consequently \(e\le10\) for \(k=3\) and \(e\le12\) for \(k=4\). Also both \(P,P+1_D\) have weight below 480. Otherwise their combined weight is at least \(480+464\), adding \(192\cdot8/N=3/4\) to the last lower bound, impossible.

Each of these polynomials must be invariant along the one-dimensional radical of the corresponding polar form. Indeed the derivative in that direction on the ten-dimensional quotient is quadratic or lower, since the top quartic omits the radical variable. If nonzero its support has size at least 256. The difference of the weights on complementary transverse hyperplanes, as the hyperplanes vary, gives all Fourier coefficients of the signed indicator of this support up to sign. Some such difference has magnitude at least 16 by Parseval. Both transverse sections have weight at least 232, giving at least 480 in total, impossible.


### Rank six

Here \(w\) has three coordinates. Both radicals are the same line in the \(w\)-space, perpendicular to \(\lambda_1,\lambda_2\). Take this line to be the last \(w\)-direction, so \(P\) depends only on \(u,w_1,w_2,x,y\).

The 768 active Fourier positions consist of three disjoint sets of size 256, one for each nonzero cell. Choose a cell with discrepancy at most three. For fixed \(u\) in that cell let \(h=(-1)^F\), and put \(g=(18-hX)/8\), a nonnegative integer of parity \(P\). On averaging \(hX\) over \(w\), only the 256 positions of that cell's \(w\)-frequency enter. If \(s\) matched all the signs of the cell spectrum, this average would be 16, since Fourier inversion with magnitudes \(1/2\) in place of \(1/32\) gives 16 times the signed cell indicator. The discrepancy at most three changes this average by at most \(3/2\). Thus \(\sum_w g\le 2+3/2\). There are at most three ones of \(P\) over \(w\), hence at most one over \(w_1,w_2\) by the radical invariance.

On each nonzero cell the only quartic terms of \(P\) are the divided square \(C_3\) of the three paired products in \(u\). Write
\[
 P=c(u) w_1w_2 + a(u)w_1+b(u)w_2+d(u)
\]
on the chosen cell. The parity of the number of ones over \(w_1,w_2\) is \(c(u)\), which is affine. It must be identically one. Otherwise \(P\) would vanish identically, or vanish on a hyperplane of the six \(u\)-coordinates. Neither is possible: the nonsingular rank-six polar form restricts to rank four on any hyperplane, with nonzero divided square.

The single point over each \(u\) gives \(d=ab\), by factoring the indicator as \((w_1+b)(w_2+a)\). Thus the two quadratic leading forms of \(a,b\) have wedge product \(C_3\). Each and their sum have rank at least four. A zero form or a decomposable two-form in their span would make the product zero or divisible by a linear factor, already excluded by the hyperplane argument.

On another cell the coefficient \(c\) is still constant in \(u\): no degree-four term can contain two \(w\)-bits, one \(u\)-bit, and an index bit. If \(c=1\) there are at least 128 ones in that cell. If \(c=0\), the quadratic leading parts of \(a,b\) can change by multiples of the rank-six form of \(Q\), because the relevant degree-four terms come from a coupled pair times a paired \(u\)-product. At least one of \(a,b,a+b\) has unchanged quadratic part, and all three still have nonzero quadratic parts. Indeed, if the original span contained the form of \(Q\), its product with a two-form would be \(C_3\). This would require the three paired coefficients of that two-form to have pairwise sums all one, impossible.

Hence the weights of the three polynomials on six bits are at least 24, 16, 16 in some order. The number of \(u\) where \(a,b\) are not both zero is half the sum of their three weights, at least 28. Each gives four ones over the three \(w\)-bits, for at least 112 ones on that cell. Finally \((1+F)P\) on the zero cell has degree six with the full product of the six \(u\)-coordinates present, since each of the three paired products contributes once. Thus it has at least eight ones by minimum distance. Altogether \(P\) has at least \(128+112+112+8=360\) ones off \(D\). This gives \(d_0\ge (112\cdot224+192\cdot360)/2048=46\), impossible since the origin incurs an additional loss.

### Coupled rank eight

Write \(w\) as one bit. By a change of the two index coordinates we may suppose that the cross term is \(xw\), since \(T\) is the indicator of the three nonzero indices. The radical directions of the two rank-ten forms are \(y\) and \(y+w\), meaning the corresponding unit vector and sum of unit vectors. One leaves \(P\) invariant, and the other leaves \(P+1_D\) invariant. On the two cells with \(x=1\), both thus leave \(P\) invariant. In particular there \(P\) is a function of \(u\) alone, with leading term \(C_4\), the divided square on eight bits. Its support spans the whole eight-space affinely, since on every hyperplane the restricted form has rank six and nonzero divided square.

Fix \(u\), average \(hX\) over the four positions \((y,w)\) with \(x=1\), and again put \(h=(-1)^F\). The 512 positions counted by \(e\) are exactly those projected onto by this average. Indeed the signed indicator of \(x=1\) has one fixed character in \((y,w)\), a rank-eight quadratic sign in \(u\), and two Fourier components in \(x\). Their magnitudes are \(1/32\), so perfect sign agreement would give the value 16. With discrepancies the average is at least \(16-e/2\).

For every \(u\) with \(P(u)=1\), all four nonnegative integers \((18-hX)/8\) are odd, so the average of \(hX\) is at most 10. Thus \(e\ge12\), forcing equality. Every individual nonzero discrepancy must therefore contribute its maximum possible loss at every such \(u\). For two discrepant positions, dividing the two required signs gives a signed character of \(u\) which must be constant on that support. Since the support spans affinely, their \(u\)-frequencies coincide. Only the two choices of the \(x\)-frequency remain, each contributing at most two to \(e\). This contradicts \(e=12\).
