# Two more exclusions in degree eleven

Use the notation of [the linear case](linear11.md), but suppose the polar rank of \(T\) is two. We show that \(\operatorname{wt}(T)\) cannot be 512 or 1024 on eleven bits. The third possible weight, 1536, is only partially addressed by this argument.

Write \(X=(C-D)/2\), \(Z=(C+D)/2\), \(r=(-1)^T\). Thus \(|X|\le18\), \(|Z|\le17\), \(X(0)=0\), \(X\equiv2T\bmod4\), \(Z\equiv r\bmod4\), and \(\mathbb E(X^2+Z^2)=512\). Each pair of normalized Fourier coefficients of \(X,Z\) at a common character is one of \((\pm1/2,0),(0,\pm1/2)\), by inversion of \(C,D\).

On using the pointwise bounds for \(L\) and Parseval, we get
\[
 \mathbb E[1_{A_0}(-L)]\le 2\mathbb E[r(C+D)]-2+
 \mathbb E[1_{A_1}M],
 \quad
 M=\min\{24+\tfrac{28}{9}(-1)^U(C-D),136-192(H+G)\}.
 \tag{2}
\]
The initial term \(2\mathbb E[r(C+D)]-2\) is at most 2, by the character absolute sum of \(r\). On any affine nine-flat \(F\subset A_1\) where \(U\) has rank \(2j\),
\[
 \mathbb E_F M \le24+\tfrac{112}{9}2^j.
\]
Indeed, conditional correlations of \(C-D\) with a character are bounded by four, by expanding the flat indicator. For \(j=3,4\) the second expression in the minimum gives \(\mathbb E_F M\le88\), since \(H,G\) have relative weight at least \(1/8\) each on \(F\). The case \(j=4\) is in the linear proof. For \(j=3\), restrict to the six paired variables. Each quartic has leading terms \(\sum_{i<k} x_i y_i x_k y_k\). On its support the matrix of binary dot products of the six coordinate evaluation vectors exchanges each \(x_i,y_i\), by extracting the complementary degree-four coefficients. Its rank is six. The nonzero constant evaluation vector is in the radical after adjoining it to the span of the six vectors, since all linear moments and the weight are even. Thus the support has at least eight points.

## Weight 512

The one-set of \(T\) is a nine-flat and its zero-set is the union of the other three parallel nine-flats. On these four flats \(U\) has common rank \(2j\). For \(j\ge1\) the left side of (2) is at least \(84(1-2^{-j})\), since \(-L\ge224U\) there. This exceeds \(2+(24+112\cdot2^j/9)/4\) for \(j=1,2,3,4\).

Now \(j=0\) gives a budget \(2+(24+112/9)/4<12\). If \(U\) is nonzero on any of the three zero flats the cost is at least \(224/8\), so \(U=V=0\) on \(A_0\). Any nonzero \(H\) or \(G\) there costs at least \(384/32=12\), by the degree-three minimum distance on a nine-flat. Thus \(C,D\equiv1\bmod16\) on \(A_0\).

Apply the next two minimum-distance arguments of the linear case on \(A_0\), which is a union of three parallel flats with each pair forming an affine ten-flat. A polynomial of degree at most \(s\) on every such ten-flat, nonzero somewhere on \(A_0\), is nonzero on both pairs through one of the three flats. Its weight on \(A_0\) is consequently at least \(2^{10-s}\). The next bits \((C-1)/16,(D-1)/16\bmod2\) have degree at most four on each pair by finite differences. Either one being nonzero costs at least \(512/32=16\). Thus \(C,D\equiv1\bmod32\) there, and the degree-five zero indicator from the linear proof costs at least \(1024/64=16\), impossible.

## Weight 1024

Use linear coordinates \((x,y,z,w)\) with three bits \(x,y,z\), eight bits \(w\), and \(T=xy+z\). Each of \(A_0,A_1\) consists of four cells indexed by \((x,y,z)\), each containing all \(w\). Every partition of the four cells of \(A_0\) into pairs gives two nine-flats. Translating them by the unit vector in the \(z\) direction partitions \(A_1\) into parallel counterparts.

If \(U\) is nonzero on a nine-flat in such a pair, its contribution to the conditional average of \(-L\) exceeds the corresponding upper bound on \(\mathbb E_F M\) by strictly more than 4. Indeed the lower bounds for \(j=0,1,2,3,4\) are respectively \(112,56,84,98,105\); the upper bounds are \(24+112\cdot2^j/9\) for \(j=0,1,2\) and 88 for \(j=3,4\). Therefore if \(U\) were nonzero on at least two cells of \(A_0\), pairing them separately would contradict (2). It is nonzero on at most one such cell.

Put
\[
 F=(X-2T)/4\bmod2,\qquad J=(Z-r)/4\bmod2.
\]
They have degree at most three by the integer character expansion, and \(F+J=U\) has degree at most two. The preceding argument applies after any translation of the odd half \(Z(a)\mapsto Z(a+t)\), which is an invertible linear shear of the full frequency space. To normalize again, multiply both \(X(a),Z(a+t)\) by the common signed character \(r(a)r(a+t)\). On \(A_0\) the new \(U\) equals \(F(a)+J(a+t)\) modulo 2, since \(X(a)\) is divisible by four and \(r(a)=1\). Thus for every translation, the restrictions of \(F\) and translated \(J\) agree as functions of \(w\) on at least three of the four cells of \(A_0\).

We use a shifted energy estimate. Let \(\phi=T(-1)^F\) and define
\[
 d_X=256-(X-2\phi)^2,\qquad d_Z=256-(Z-r)^2.
\]
Both are nonnegative by the residue classes. In particular on \(T=1\) one has \(X\equiv 2\phi\bmod8\), and on \(T=0\) one has \(|X|\le16\). We have
\[
 \mathbb E(d_X+d_Z)=4\mathbb E(\phi X)+2\mathbb E(rZ)-3.
 \tag{3}
\]
The first correlation is bounded by one half the absolute sum of the normalized Fourier coefficients of \(\phi\), and the second by 1. Also \(d_Z\ge112J\), and \(d_X\ge112F\) on \(A_0\). The value \(J\equiv1\) is impossible even by Cauchy, since \(\mathbb E(\phi X)\le\sqrt{\mathbb E\phi^2\,\mathbb E X^2}\le16\).

### The odd-half correction vanishes

Suppose \(J\) is nonconstant. For a uniformly random translation, the probability of matching a fixed constant pattern on a cell equals the fraction of all eight cells on which \(J\) is that constant. The probability of matching a fixed nonconstant pattern is at most \(1/2\), since at least two distinct patterns are obtained by translations within that cell. The expected number of matches is at least three. Thus one constant occurs on a fraction \(p\ge3/4\) of the cells. In fact all four \(F\)-patterns on \(A_0\) must equal that constant. Otherwise the expected number of matches is at most \(3p+(1-p)<3\). Since \(F(0)=0\), the constant is zero.

The support of \(J\) now meets at most two cells, and two such cells must differ only in \(z\). Indeed the six differences of pairs of distinct indices of \(A_0\) are precisely the nonzero vectors other than the unit vector in \(z\). Any such difference would permit a translation giving two mismatches. Thus \(J\) is a two-bit point indicator in \((x,y)\) times an affine function of \((z,w)\), by its degree bound. Since \(F+J=U\) is quadratic and \(F\) vanishes on \(A_0\), each coefficient of two distinct \(w\)-coordinates in \(F\) is constant and zero. Thus on each cell \(F\) is affine in \(w\). The function \(\phi\) is a sum of four signed characters restricted to cells. Its normalized Fourier absolute sum is at most four. Equation (3) gives a budget of 7, less than the \(112/8=14\) required by a nonzero cubic \(J\). This proves \(J=0\).

### The even-half correction on \(A_0\)

Now \(F=U\) is quadratic, zero on at least three cells of \(A_0\). Again the coefficients of products of two \(w\)-coordinates vanish, giving the same budget of 7. If \(F\) is nonzero on any cell in \(A_0\), its weight there is at least 128, contributing at least 7 already, with an additional positive contribution from the origin, impossible. Thus \(F\) vanishes on \(A_0\). Its linear coefficients in \(w\) are affine in the three index bits and vanish on four affinely independent points, so \(F\) depends on the three index bits alone.

### Last two bits

Thus \(F\) is a quadratic of the three index bits, zero on \(A_0\). Consequently the support of \(F\) among the four indices of \(A_1\) has even cardinality. The product of the four signs of \(\phi\) on these indices is positive. On the four affinely independent points these signs extend to a signed character, and in particular \(\phi\) is \(T\) times that character. Its normalized Fourier absolute sum is \(3/2\), since \(T=(1-r)/2\) and \(r\) is balanced. Hence (3) is at most 2.

Both \(X-2\phi\) and \(Z-r\) are divisible by eight. The next parity bits after division by eight have degree at most four. This follows from the character expansion, since \(\phi\) and \(r\) depend on only three coordinates. Each nonzero parity contributes at least \(192/16=12\), so both vanish. The binary polynomial \(1+(X-2\phi)/16\bmod2\) now has degree at most five and equals 1 at zero. It contributes at least \(256/32=8\), the final contradiction.


## A restriction on the remaining weight 1536

In this case choose \(T=x+y+xy\) on two index bits and write \(w\) for the other nine. With \(F,J,\phi,d_X,d_Z\) as before, \(F\) cannot be affine in \(w\) on each of the three cells of \(A_1\).

Otherwise the normalized Fourier absolute sum of \(\phi\) is at most three. In place of (3) the constant term is now \(-4\), so
\[
 \mathbb E(d_X+d_Z)\le 2\cdot3+2-4=4.
\]
The cubic \(J\) vanishes by minimum distance. Hence \(F=U\) is quadratic, and its restriction to \(A_0\) must vanish since even a relative quarter of that cell costs 7. Now \(F\) is affine in \(w\) on each cell and \(TF=F\), so the integer function \(2\phi=2T-4F\) has degree at most four modulo 16 and at most five modulo 32. For the latter statement write \(F\) as the sum of the three separate cell indicators multiplied by its affine restrictions. This is an ordinary integer sum since their supports are disjoint. Modulo eight each affine restriction has integer degree at most three. The last two bits argument above therefore applies with budget 4, again impossible.


Suppose more generally that \(F\) is quadratic and has polar rank two upon restriction to the direction of the four cells. We show this is also impossible. On each cell the Fourier absolute sum of its sign is 2. Thus \(\phi\) has normalized Fourier absolute sum at most 6 and the budget becomes 10. Again \(J=0\). The weight of \(F\) on \(A_0\) is 128, 256, or 384. Its cost is at least 112 per point, so only 128 is possible. This minimum support \(D\) is an affine seven-flat, as follows by writing the restricted quadratic as one paired product plus an affine function.

The binary polynomial
\[
 P=(X-2T-4F)/8+TF\bmod2
\]
has degree at most four by the integer character expansion and finite differences. Off \(D\) it equals \((X-2\phi)/8\bmod2\), so each one costs 192. Any point of its support outside \(D\) lies in an affine hyperplane disjoint from \(D\), giving at least 64 such ones by minimum distance. Together with the cost on \(D\) this exceeds the budget. Thus \(P\) is supported on \(D\), and hence constant on \(D\) by minimum distance. On \(D\) we have \(X\in\{\pm4,\pm12\}\), so the constant bit selects either \(\{4,-12\}\) or \(\{-4,12\}\). Consequently \(X^2=48\pm8X\) there with a fixed sign. The contribution from \(D\) to \(\mathbb E d_X\) is at least \(13-\tfrac12|\mathbb E_D X|\).

On the other hand, \(\tfrac12|\mathbb E_D X|+2\mathbb E(rZ)\le5\). Indeed, the normalized spectrum of \(8\,1_D\) has 16 entries of magnitude \(1/2\); the support contains the four entries of magnitude 1 of the spectrum of \(2r\), since \(D\) is contained in the zero cell. The disjoint spectra of \(X,Z\), each bounded by \(1/2\), yield the bound \((12/2+4)/2=5\). Therefore
\[
 \mathbb E(d_X+d_Z)
 =4\mathbb E(\phi X)+2\mathbb E(rZ)-4
 \le 13-\tfrac12|\mathbb E_D X|.
\]
This leaves no budget for the origin, which lies outside \(D\) and has \(d_X=256\), a contradiction.


### Excluding rank four on the nine-dimensional direction

Assume \(F\) is quadratic and has rank four on that direction. Each cell restriction of \((-1)^F\) now has normalized Fourier absolute sum 4. The budget for \(\mathbb E(d_X+d_Z)\) is at most \(2\cdot12-2=22\). Also \(J=F+U\) is quadratic, so \(J=0\), since any nonzero quadratic costs at least 28.

Write each cell in coordinates \((u,w)\) with four paired bits \(u\) and five radical bits \(w\). For \(D=A_0\cap\{F=1\}\) the possible sizes are 192, 256, 320, with cost at least 112 per point. The polynomial \(J'=(Z-r)/8\bmod2\) has degree at most four, so if nonzero it costs at least 12. Since the contribution on \(D\) is at least 10.5, this is impossible. Hence \(Z\equiv r\bmod16\). Thus on each cell the order-four integer coefficients of \(X=C-Z\) are divisible by 16. On each cell the polynomial
\[
 P=(X-2T-4F)/8+TF\bmod2
\]
has degree four with unique leading term \(u_1u_2u_3u_4\), by the divided-square calculation in the linear case. Globally it has degree at most four. In each of the three cells of \(A_1\) its weight is at least 32, and each such point costs 192. Thus \(|D|=192\), since \(256\cdot112+96\cdot192>22\cdot2048\). The budget allows at most \(122\) ones of \(P\) off \(D\). In particular on each cell of \(A_1\) there are at most 58.

In fact each of these three restrictions is the indicator of one value of \(u\), independent of \(w\). For each fixed \(w\) the number of ones in \(u\) is odd, so at most 13 of the 32 fibers can have more than one point. Whenever the fiber is a singleton, its position is determined by the four cubic coefficients in \(u\). These coefficients do not depend on \(w\) since the only degree-four term is the full product in \(u\). Subtracting that singleton indicator gives a polynomial of degree at most three, of weight at most \(58-32+2\cdot13=52\), forcing it to vanish by minimum distance.

On cell \(A_0\), the set \(D\) is exactly the product of a six-point set \(D'\) in \(u\) with the full \(w\)-space, since a rank-four quadratic of weight 192 is constant on radical cosets. The sum modulo two of the four cell restrictions of \(P\) has degree at most two in \((u,w)\), by taking the mixed index derivative. There are at most 26 ones on \(A_0\) outside \(D\). If a quadratic term in \(w\) were present it would give at least eight ones on each of the ten \(u\)-fibers outside \(D'\). Hence the \(w\)-dependence is linear with coefficients affine in \(u\). A nonzero coefficient is active at eight or more \(u\)-values, including at least two outside \(D'\), giving at least 32 ones there. Thus \(P\) is independent of \(w\) on \(A_0\) too, and supported on \(D\) there.

On the four-bit space the weight of \(P|_{A_0}\) is odd by its degree-four coefficient. The sign function \((-1)^P1_{D'}\) has normalized Fourier absolute sum \(3/2\). Indeed its six nonzero values have an odd number of minus signs, and every character changes an even number of them, as the xor of the support of a quadratic on four bits is zero. Each unnormalized Fourier coefficient is therefore 0 or \(\pm4\); there are six nonzero ones by Parseval. Lifting this function to \(D\) and setting it zero elsewhere preserves its normalized Fourier absolute sum.

On \(D\) one has \(X^2=48-8(-1)^P X\). The contribution from \(D\) to \(\mathbb E d_X\) is therefore at least \(208\cdot 192/2048 -8\cdot(3/2)/2=13.5\), by the Fourier coefficient bound on \(X\). Adding the contribution \(96\cdot192/2048=9\) on \(A_1\) exceeds the budget of 22, a contradiction.
