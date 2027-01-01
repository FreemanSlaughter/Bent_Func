# A further obstruction in degree nine

Use the notation of coupled.md. For a twelve-bit function of degree at most nine, Y=W/8 has linear parity whenever 8 divides W, because its order-two coefficients are half-sums of signs on ten-flats, hence even. In fact balancedness and degree ≤9 imply 8 divides W as well: W(0)=0, and the order-one coefficient in W is twice a sum of signs on an eleven-flat, divisible by eight. Normalize the nonzero parity to c. We make the additional assumption that the sign r≡Y1 mod 4 is a quadratic phase. Its rank must then be ten by coupled.md. The argument below shows that T=(Y0/2) mod 2 is either zero or a quadratic of weight 512 and polar rank two. This leaves the genuinely cubic phase case untouched.

In degree at most eight the additional assumption is automatic and T has the same polar form as the exponent of r, because the order-three coefficients of Y, including those involving c, are divisible by four. Thus degree at most eight is excluded outright.

## Defect bounds

Write r=(−1)^q for the quadratic q with polar form B of rank ten on the 11-dimensional frequency slice V. As in coupled.md, d0+d1≤480. Define the functions
    H1 = (Y1−r)/4 mod 2,      H0 = (Y0−2T)/4 mod 2
using the lift of T with values 0 and 1. Both have degree at most four. Their quartic parts sum to C(B)+C(B_T), where C denotes the divided square, whose entries are the four-coordinate Pfaffians. This follows from the common order-four coefficients of Y0 and Y1 modulo 8, and the sign expansions of r and 1−2T.

We have
    d0 ≥ 1 + (7/16) wt(T) + (3/4) wt(H0 on T=0),
    d1 ≥ (3/4) wt(H1).
The 1 counts the frequency zero, where Y0=T=H0=0. At a position with T=1 we have |Y0|≤6. On T=0 a one in H0 gives |Y0|=4.

If H1 vanishes, Z=(Y1−r)/8 takes values 0,±1 and d1 counts its zeros. Their indicator 1+Z mod 2 has degree six with leading part
    sum_{i<j<k} x_i y_i x_j y_j x_k y_k
in coordinates adapted to the five pairs of B. Indeed all coefficients of Y1 of order ≥6 vanish modulo 16, and those of r follow by expanding its paired and linear factors. On either of the two ten-dimensional slices obtained by fixing the radical coordinate, form the Gram matrix over F₂ of the 45 squarefree quadratic monomials evaluated at these zeros. Two monomials pair to 1 exactly when disjoint and their union consists of two full pairs. This follows by summing the product with the zero indicator over all ten variables. Products of degree below four give zero, and otherwise only the complementary degree-six coefficient contributes. Thus the 40 monomials meeting two different pairs form a permutation block, and the five full pairs give J+I of rank four. Each slice contains at least 44 zeros, so d1≥88.

If wt(T)≥896, then d0≥393 so d1≤87. A nonzero H1 has weight at least 128 and would cost at least 96. The zero case costs at least 88. Consequently wt(T)<896. Quadratic weight formulas leave only T=0, rank two of weight 512, or rank four of weight 768.

## Exclusion of rank four

Suppose wt(T)=768. Now d0≥337 and d1≤143. Thus H1 is zero or has weight below 192. In the latter nonzero case its support is an affine seven-flat. Here is a short proof of the weight gap. For a nonzero degree-at-most-d function on n bits with weight below (3/2)·2^{n−d}, d>0 and n≥d (here n−d=7), let t be the largest dimension of a flat disjoint from its support. Each other coset of its direction contains at least 2^{t+1−d} support points by applying the minimum weight bound on the union of that coset with the empty flat. If t≤n−2 the total weight is at least (2^{n−t}−1)·2^{t+1−d}≥(3/2)·2^{n−d}. So the function is supported in a hyperplane, reducing n and d by one. Iteration gives the claim.

Write D for the quartic part of H1. It is zero or decomposable. Let h be the weight of H0 on T=0. The defect bounds give h≤73 if D=0, using d1≥88, and h≤62 if D≠0, using d1≥96.

Let R be the seven-dimensional radical of B_T. The form T vanishes on R and descends to a hyperbolic quadratic in V/R of dimension four. Its zero set consists of ten points, partitioned outside zero by three mutually disjoint two-dimensional directions. Indeed in coordinates (x1,x2,y1,y2) with T=x1 y1+x2 y2 one can take the x-plane, the y-plane and the graph y=(x2,x1). Thus T=0 is the union of three nine-spaces with pairwise intersection R.

On every such nine-space the quartic part of H0 is C(B) restricted there, plus the restriction of D. The restricted B has rank at least six, so choose a nondegenerate six-space inside and split the nine-space into its eight cosets. On each coset form the six-by-six Gram matrix of the linear coordinates on the support of H0. Complementary quartic coefficients determine it, just as for the degree-six calculation above. The contribution from C(B) is nonsingular of rank six. The contribution from a decomposable four-form has rank at most two, as is seen by choosing a basis in which it is the product of four coordinates. The weight on each coset is even and the vector sum of its support vanishes, by the degree bound of four. Thus in the nonzero case the Gram rank is strictly smaller than the support size. Consequently the weight is at least eight if D=0, or at least six if D≠0. Each nine-space therefore contributes at least 64 or 48, respectively.

On R and its nine other cosets inside T=0, the common quartic part of H0 must vanish. Otherwise each coset contributes at least eight, contradicting h≤73. Therefore every nonzero such restriction costs at least sixteen. If h_R denotes the weight on R, summing the nine-space estimates gives h+2h_R≥192 in the case D=0 and ≥144 otherwise. Thus h−h_R≤13 in the first case and ≤21 in the second. At least eight of the nine noncentral cosets have identically zero restriction.

In a fixed splitting V=R⊕Z all cubic coefficients of H0 on the R-fibers are affine in z∈Z. They vanish identically because a hyperplane of the four-dimensional quotient meets the ten-point hyperbolic quadric in at most six points (by its Walsh spectrum). Hence the 3R+1Z part of the quartic C(B)+D vanishes as well. The term C(B_T) has no R-coordinate.

This is impossible. The rank of B restricted to R is at least two, and C(B)|R=D|R implies it is at most four. Indeed in rank at least six the divided square restricts on some six-space to a form dual to a rank-six matrix, whereas a decomposable restriction has dual rank at most two. Put R' equal to the radical of B|R. For z∈Z the contraction of C(B) with z on three R-arguments is B|R wedge B(z,·)|R.

* If B|R has rank two, then R' has dimension five, contains the one-dimensional radical of B (since the pairing R'→Z* has that kernel and Z has dimension four), and the map Z→(R')* has rank four. The contractions therefore span a space of dimension at least four, by testing on a fixed nondegenerate pair in R and a vector of R'. But D|R=0, so the four defining linear forms of a nonzero decomposable D have restricted span of dimension at most three. Its contractions with z on three R-arguments span a space of dimension at most one.
* If B|R has rank four, then D|R is the volume form on the four-dimensional quotient R/R'. Its four defining linear forms vanish on R'. Hence all its contractions vanish when one of the R-arguments lies in R'. This fails for C(B): choose a vector in R' outside the radical of B, a z pairing nontrivially with it, and a nondegenerate pair in R.

Both cases contradict vanishing of the 3R+1Z part, excluding rank four.
