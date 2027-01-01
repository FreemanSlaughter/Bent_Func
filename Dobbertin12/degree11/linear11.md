# An obstruction in degree eleven from the linear part of the Walsh spectrum

Let \(f:\mathbb F_2^{12}\to\mathbb F_2\) be balanced, of degree eleven, and suppose \(|W|\le72\) for its unnormalized Walsh spectrum. Then \(W/4\bmod2\) is a nonzero linear form. Write \(K\) for its kernel.

**Proposition.** The quadratic function \(W/8\bmod2\) on \(K\) has nonzero polar rank. Thus an example must have a nonzero quadratic term even after restricting to the hyperplane where the Walsh coefficients are divisible by eight.

## Normalization

The integer multilinear coefficient of the Walsh polynomial on a nonempty set of \(d\) frequency coordinates is \((-2)^d\) times a sum of signs on an input flat of codimension \(d\). This proves the stated linearity, and a degree-eleven monomial omitting coordinate \(i\) makes the coefficient at \(i\) of \(W/4\) odd by balance. On \(K\), the same expansion in adapted coordinates shows that \(W/8\bmod2\) is quadratic by finite differences.

Choose frequency coordinates \((a,c)\) with \(a\in\mathbb F_2^{11}\) and \(W/4\equiv c\bmod2\). Let \(C\) and \(-D\) be half the Walsh spectra of the two corresponding sign slices of \(f\). Thus
\[
 W(a,0)=2(C-D),\qquad W(a,1)=2(C+D).
\]
Both \(C,D\) are odd, and they coincide modulo four. Each is a signed character modulo four, by the same integer expansion. By multiplication by a common signed character, corresponding to translating and possibly complementing both input slices, take \(C,D\equiv1\bmod4\). In particular
\[
 |C+D|\le34,\qquad |C-D|\le36,\qquad C(0)=D(0).
\]
With \(\mathbb E\) denoting uniform average over \(a\), we have \(\mathbb E C^2=\mathbb E D^2=512\) and \(|\mathbb E[C\chi]|=|\mathbb E[D\chi]|=1/2\) for every character \(\chi\).

Define the binary functions
\[
 U=(C-1)/4\bmod2,\quad V=(D-1)/4\bmod2,\quad T=U+V,\quad
 H=(C-1+4U)/8\bmod2,\quad G=(D-1+4V)/8\bmod2.
\]
Here \(U,V\) are quadratic and \(T=W(a,0)/8\bmod2\). If \(T=0\) identically then \(W(a,0)/4\) is divisible by four, hence has magnitude at most 16. Also \(Y=W(a,1)/4\equiv1\bmod4\), so \((Y-1)^2\le256\). As \(\mathbb E Y\le1/2\), this gives \(\mathbb E Y^2\le256\), contradicting Parseval since \(W(0,0)=0\).

Suppose now \(T\) is nonzero linear. Let \(A_i=\{T=i\}\) and let \(\mathbb E_i\) denote the conditional mean. The polar ranks of \(U,V\) on both flats coincide, say \(2j\), \(0\le j\le5\).

## Pointwise bounds

Set \(L=(C-1)^2+(D-1)^2-1024\). On \(A_0\),
\[
 L\le-224U.
\]
On \(A_1\) both of the following hold, with \(R=(-1)^U\):
\[
 L\le24-4(C+D)+\tfrac{28}{9}R(C-D),\qquad
 L\le136-4(C+D)-192(H+G).
\]
On \(A_0\) with \(U=V=0\) three finer bounds will be used. If \(H\) or \(G\) is nonzero then \(L\le-384\). If \(H=G=0\) but \(C\) or \(D\) differs from 1 modulo 32 then \(L\le-512\). If \(C=D=1\) then \(L=-1024\). These elementary inequalities are verified by the accompanying `check_linear11.py` over the 18 possible values of each variable.

In combining the bounds note that
\[
 \mathbb E_0 L+\mathbb E_1 L=4-4\mathbb E(C+D),\qquad
 4\mathbb E(C+D)-4\mathbb E_1(C+D)
 =4\mathbb E[(-1)^T(C+D)]\le4.
\]
Consequently
\[
 -\mathbb E_0 L\le24+\tfrac{28}{9}\mathbb E_1[R(C-D)]
       \le24+\tfrac{56}{9}2^j,\qquad
 -\mathbb E_0 L\le136-192\mathbb E_1(H+G).                  \tag{1}
\]
For the first estimate, the expansion of \(R|_{A_1}\) in intrinsic characters has coefficient absolute sum \(2^j\), since it is a quadratic sign of rank \(2j\). Each intrinsic character extends up to sign to the ambient space and has conditional correlation at most 1 with each of \(C,D\), by decomposing \(1_{A_1}\) into two characters.

For \(j=1,2,3\), the bound \(-\mathbb E_0L\ge112(1-2^{-j})\) from the weight of \(U|_{A_0}\) contradicts the first inequality of (1).

## Larger polar ranks

On \(A_1\), the fourth-degree terms of \(H\) and \(G\), in coordinates putting the common quadratic part of \(U,V\) in the form \(\sum_{i=1}^j x_i y_i\), are
\[
 \sum_{i<k}x_i y_i x_k y_k.
\]
Indeed, the coefficient of degree \(d\) in \(C,D\) is divisible by \(2^d\) for \(1\le d\le10\), from the character expansion in any affine coordinates; the order-eleven term is divisible by \(2^{10}\). In lifting the Boolean quadratic \(U\) to its integer values 0 and 1, the terms of degree four modulo four come from pairs of disjoint quadratic monomials, each with coefficient \(-2\). This gives the asserted top terms, and analogously for \(G\).

For \(j\ge4\), fix all variables except four of the pairs. Each resulting polynomial on eight variables has weight at least 32. To see this, fix the four \(x\) coordinates next. The cubic part in \(y\) is independent of \(x\). If nonzero, each of the 16 restrictions has weight at least two. Otherwise the six quadratic coefficients in \(y\) have the form \(x_i x_k+\ell_{ik}(x)\), with affine \(\ell_{ik}\). They vanish simultaneously at at most five points. Indeed, by an invertible affine change on \(x\) one may place an affine basis of their common zero set at \(0,e_1,\ldots,e_s\), simultaneously recombining the six equations by an invertible matrix to preserve their distinct quadratic leading monomials. This works because substitution acts invertibly on quadratics modulo affine terms. On that span the affine corrections vanish, and the only common zeros of the products \(x_i x_k\) are those basis points. Thus at least eleven of the restrictions have weight at least four each.

It follows that \(\mathbb E_1(H+G)\ge1/4\), so (1) gives \(-\mathbb E_0L\le88\), whereas \(112(1-2^{-j})\ge105\).

## The zero-rank restriction

For \(j=0\), (1) gives \(-\mathbb E_0L\le272/9<32\). Any nonzero affine \(U|_{A_0}\) contributes at least 112, hence \(U=V=0\) there. On this ten-flat, \(H=(C-1)/8\bmod2\) and \(G=(D-1)/8\bmod2\) have degree at most three by coefficient divisibility. If either is nonzero, its relative weight is at least \(1/8\), giving loss at least \(384/8=48\). Thus both vanish. The next bits \((C-1)/16\bmod2,(D-1)/16\bmod2\) have degree at most four, and any nonzero one gives loss at least \(512/16=32\). They too vanish.

Hence \(C,D\) take only the values \(-31,1,33\) on \(A_0\), and at each position at most one differs from 1. The polynomial
\[
 P=1+(C-1)/32+(D-1)/32\bmod2
\]
has degree at most five on \(A_0\), equals 1 at zero by \(C(0)=D(0)\), and is supported precisely where \(C=D=1\). The minimum distance of \(\mathrm{RM}(5,10)\) gives loss at least \(1024/32=32\), the final contradiction.
