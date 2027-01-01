# A minimum rank-two inactive label at weight 1024

Consider the [scalar comparison](scalar1024.md) with N=0, H affine, K=q+M of weight 64 and M of type 31 or 41. In particular the quadratic correction to the u difference has polar M, so V has fourth part Γ(M) and O is affine in the [simultaneous parity test](gram8.md). Choose the cheaper of the two v settings for this parity charge. Write

    E=A+qH,     e=wt(E on K=0),
    y=wt(V on K=1),    w=wt(V+E+O on K=0).

In units with ceiling 6256 the baseline including these parities is at least

    56j+896+28e+24(y+w).

The scalar floors for j are 60 and 66, respectively. Take affine coordinates in which K=ab. The restriction of q to a six-dimensional section with a,b fixed has rank six or four, respectively. Indeed, a symplectic factor plane for K splits off one pair from q and gives type 31. An isotropic factor plane gives type 41, with a,b in separate pairs of q.

The fourth parts of E and V on every section are the divided square of this restricted polar. Thus y is at least eight or four respectively and e is at least three times that bound. For rank four use the degree bound. For rank six the complementary dual of the fourth part is a nonsingular alternating matrix. The support has even size and xor zero by degree, and its binary second moment matrix is that dual. If the support has size m, its six coordinate rows are independent, have even parity and span a nondegenerate space under the dot product. This gives m≥8.

## Spectral bounds

By the [balanced frequency comparison](manybal8.md) the zero u frequency contributes at least

    Z = 1152−128·mean(t+(t'−16)₊),

where t,t' are the absolute unnormalized Walsh coefficients of E and E+q respectively on K=1, on its six intrinsic coordinates. The affine sign H can be dropped since it only permutes the coefficients. Extension by zero repeats each coefficient four times in absolute value. The term above 16 comes from the cost of occupying z frequency one.

On K=0 let B₀,B₁ be the mean absolute unnormalized transforms on eight bits of its indicator signed by E and E+q. The nonzero u frequency contributes at least

    max(0, 3456−128(B₀+B₁), 3456−1728−36e).

For the last bound replace E by zero as in [the two signed estimates](zu8.md). The unsigned indicator has mean absolute transform 3/2. Signing by q gives 12 in either case. In type 31 the sign splits into a six-bit quadratic bent sign and a three-point sign on two bits. In type 41 the two full-rank signs q,q+K have transform magnitudes 16, so their average has magnitudes 0,16 and mean square 192.

For B₀ all magnitudes have residue r₀=2e mod 8. For B₁ the residue r₁ is r₀+4 mod 8 in type 31, and r₀ in type 41. In fact e is even, and linear modulation changes each supporting negative count by a multiple of four. A linear half meets K=0 in a multiple of four points, and the intersection with its negative signs has even size by degree. Adding q changes the negative count by two mod four exactly when the product (1+K)Eq has odd weight, since q has weight divisible by four on each section. The top coefficient in this product is the product of the restricted polar and its divided square on six bits, nonzero only in type 31. The corresponding residues of t,t' are r₀+4,r₁+4 mod 8 by the [weight congruence](quartic8.md) on the whole space.

Both t and t' have mean square 64. We claim mean(t)≤7. For residue four use 16t≤t²+48. For residue zero, the Walsh coefficient divided by eight modulo two is a quadratic function of the frequency, with polar the complementary dual of the restricted fourth part. Indeed expand the character as the product of 1−2xᵢuᵢ in ordinary integers. Terms of degree at least three vanish modulo sixteen after summing, and each quadratic coefficient divided by eight has parity given by the corresponding second moment of the support of E on the section. The dual has rank six or two. Thus at least sixteen coefficients are divisible by sixteen, giving mean((t−8)²)≥16 as required. Finally (t'−16)₊ is at most t'²/64 in residue zero and (t'²−16)/64 in residue four, by checking the two nearest values to 32. This gives Z≥128 when r₁=4 and Z≥160 otherwise.

Use d=192−2e, u=8+r₀, v=8+r₁. Isolate the constant frequency in B₀ and bound the other magnitudes m by (2u+8)m≤m²+u(u+8), using the analogous inequality with v for B₁. Thus

    B₀ ≤ (d + (256·192−d²+255u(u+8))/(2u+8))/256,
    B₁ ≤ (192+v(v+8))/(2v+8).

Here d is positive in the allowed price range. The [exact check](check_ktwo.py) uses each even e, the floors on j and y and zero for w. In type 31 we obtain e≤54 and margin at most 272, hence j≤64. In type 41 the only possibilities for (e,margin) are (38,16), (40,0), (42,48), (46,42).

## Type 41

Now w≤2 and y≤6. The word V+E+O+KM has degree at most three, since Γ(M)+Γ(q)=KM at degree four. Each of its three K-zero restrictions therefore vanishes, as a nonzero cubic on six bits has weight at least eight. A cubic supported on ab=1 is ab times an affine function. Thus on K=1 we have V=E+q up to an affine correction, so y is congruent to 2−e modulo four. At e=40 the zero margin forces y=4, impossible. In the other cases y=4 by congruence. The support of V consists of four points of xor zero, an affine plane. Its direction is exactly the radical of the restricted polar of q, since the fourth part of a plane indicator is the volume on its four defining covectors. Hence E up to an affine term depends on only four coordinates on this section. This gives mean(t)≤4 by Parseval, an additional 384 in price, excluding type 41.

## Type 31

Use six coordinates x and two coordinates a,b with K=ab and q=Q(x)+ab up to affine terms, Q a sum of three disjoint pairs. The u label L of J has polar Q. The other two labels are affine and must vanish, since a nonzero one forces j≥80 by the [affine label bound](zu8.md). Thus

    j=wt(L)/2+wt(B on L=0).

Here wt(L)=112. A weight above 128 already costs too much. For weight 128 the polynomial (1+L)B has nonzero sixth part QΓ(Q), contradicting j≤64. At the minimum, L depends only on x and an affine change of x allows L=Q.

Expand B=B₀(x)+aB₁(x)+bB₂(x)+abB₃(x), now using subscripts for polynomials. Its top is Γ(Q)+abQ. On Q=0 an affine discrepancy B₃+Q, if nonzero, is one on at least sixteen of the 36 rows. Each costs at least one, exceeding the allowance of eight. Therefore B₃=Q. Each B₁,B₂ is quadratic or lower. If either has a nonzero restriction to Q=0 it is one there at least six times. Indeed, for R of degree at most two other than 0,Q,

    2 wt(R on Q=0) = wt(R)+wt(R+Q)−28 ≥ 16+24−28,

by the rank triangle and the quadratic weight formula. Each such row costs two, again impossible. Thus each of B₁,B₂ is zero or Q, and B₀ has just one error on Q=0. The error count is positive and odd by the sixth coefficient of (1+Q)B₀, and each error costs four.

Apply the initial shear of the scalar comparison so H=0 before defining E and B. Then E=A and E+B has degree at most two by restricting F+J to u=v=z=0. Thus on the three sections E is of the form

    G(x)+pᵢ Q(x)+ℓᵢ(x),

with G equal to B₀ up to a quadratic and each ℓᵢ affine. By absorbing the majority pᵢ into G, take the three bits to be 0,0,p in some order.

For completeness, the [verifier](check_ktwo.py) reduces B₀ to one representative. Translate its unique error to zero and put the resulting hyperbolic quadratic in standard paired coordinates by a linear change. The restriction of cubics or lower to the 36 zeros has dimension 35 by binary elimination, so the kernel has dimension seven. It consists exactly of Q times affine functions, since the 28 ones of Q affinely span by its spectrum. The same elimination finds one representative with fourth part Γ(Q) and this singleton error. Its differences from all others are Q times affine. Translation of x adds to the cubic part of Γ(Q) the product of Q with any chosen linear form, by nondegeneracy, and hence removes the cubic part of this difference. The change of Q under translation is affine and can be absorbed into each ℓᵢ.

It remains to try the 32768 homogeneous quadratic corrections to G, the bit p and the three linear slopes. Constant corrections can independently minimize the three weights. This leaves the absolute transforms unchanged after averaging over the two frequencies for a,b. Indeed for three magnitudes l,m,n at a fixed x frequency the mean over those four choices is

    max(l,m,n,(l+m+n)/2),

by taking the four relative sign patterns. Apply this formula for both E and E+q on K=0, using frequency shifts of the two tables for G and G+Q. In lexicographic order of the first two slopes, 6653 choices have minimized total weight e≤54. With y≥8 and Z≥128 the minimum of

    56·60+896+28e+24·8+128+3456−128(B₀+B₁)

is 6736, above the ceiling. This excludes type 31.

Run with Python 3.10 or later and assertions enabled.

    python3 check_ktwo.py
