# A sparse parity reconstruction for the balanced fixed-radical branch

Assume t=1024 and Δ_z J=0 in the [rank-ten normalization](ten.md). Then **w≤576**, improving the previous upper bound 640. With the [weight 536 exclusion](b536.md), the only weights still to consider here are 544, 552, 560, 568 and 576.

## Two further bits

Adopt the notation and shear of [the balanced case](bal10.md). Write T=q+z with rank-ten polar Q, F=D(x), J=B(x), and R=(−1)^q. Let a and i be the active and inactive X values. Write u=a−i and v=a+i. With cⱼ=(−1)^T Zⱼ on slice j use c=c₀+c₁ and l=c₀−c₁. Thus the two Fourier channels are (−Ru,Rc) and (v,Rl).

The first comparison of that proof gives v≡2 and l≡0 modulo sixteen, using only the quartic minimum 232. Define binary words

    H=(v−2)/16,    K=l/16,     E=(u−2+8D)/16,    C=(c−2+8B)/16

by integer division followed by reduction modulo two. All divisions are exact since u≡2−8D and c≡2−8B modulo sixteen. In fact 2a=u+v and 2c₀=c+l give these congruences. Both H and K have degree at most four since v and Rl have integer multilinear coefficients divisible by 32 in orders five and higher.

On the X side we have

    Ru ≡ 2R(1−4D) + 16E   modulo 32.

The same identity holds with c,B,C in place of u,D,E. Both E and C have degree eight, with top the fourth divided power of Q, as in [the moment calculation](genone.md). In detail the coefficients of Ru and Rc are divisible by 32 in orders at least five, the term 2R contributes nothing above order six, and the degree-eight contribution after division by sixteen comes from disjoint pairs of fourth-order monomials in the integer lift of D or B. In paired coordinates any choice of four pairs occurs three times. Each support has even cardinality, its point sum is zero and the sum of outer products on the support equals Q⁻¹. The last statement follows by the full-degree coefficient rule in paired coordinates and then by changing basis. In particular both weights are at least twelve, since the Gram matrix of the affine evaluations has rank ten with a nonzero constant row in its radical.

Suppose w≥584, so wt B≥292. The [integer comparisons](check_sparse16.py) use the two-channel rows in check_bal10.py with its first two corrections forced to vanish and the three lower bounds just obtained. They give wt H+wt K≤48. Both words are zero by the degree-four minimum distance. After imposing these equalities the remaining comparisons give

    wt E≤17,     wt D≤536,     Σ (−1)^D v ≥24256.                   (1)

We now reconstruct D from the support of E without using a classification of B.

## Affine dependences

Put n=wt E, so n is 12, 14 or 16. For the n points of E form the 11 by n matrix A with columns (1,x). Its Gram matrix is zero on the constant and equals Q⁻¹ on the ten coordinate rows, so the points affinely span and A has rank eleven. The kernel L of A has dimension d=n−11 and consists of even words. Its nonzero elements have weight at least four by distinctness. Its intersection with its orthogonal complement is precisely the line of the all-ones word, since the same is true of the row space of A.

Up to permuting the n positions, L determines the affine class of the point set. Indeed equal kernels mean identical row spaces, and two full row bases beginning with the same constant row differ by an invertible affine change. Permute the columns of a basis matrix for L and row reduce to obtain an identity in its first d columns. The sum of its rows is now the all-ones word, so all columns have odd weight. The [enumeration](check_sparse16.cpp) lists the remaining eleven columns as a multiset of odd d-bit vectors. It tests the evenness, minimum weight and radical conditions above. For each representative it marks as seen all changes of ordered column basis followed by sorting. These operations preserve the represented class. The counts are as follows.

| n | Multisets | Passing the tests | Representatives |
|---:|---:|---:|---:|
| 12 | 1 | 1 | 1 |
| 14 | 364 | 28 | 3 |
| 16 | 7726160 | 162842 | 43 |

The last eleven positions are affinely independent because no nonzero dependence is zero on the first d positions. Set them to zero and the ten unit vectors. The other d points follow from the basis rows of L.

## Successive reconstruction

For each such set we know Q by inverting the outer-product sum. Take q homogeneous with this polar. This changes R only by a signed character, preserving the high-order coefficient divisibility for Ru. All of the preceding affine changes are also valid since they permute Fourier characters up to sign.

The fourth part of D is Γ(Q), the second exterior divided power of Q. Start with this fourth part and determine the parts of degrees j=3,2,1 successively. In orders at least five the integer coefficients of

    R(1−4D)+8E

must vanish modulo sixteen. If a correction Y of degree at most j is added to D over the binary field, the change in the displayed expression is −4RY+8RDY. In order 4+j, the first term vanishes modulo sixteen because the integer lift of Y modulo four has degree at most 2j and qY modulo two has degree at most j+2. The second term after division by eight has top Γ(Q) times the degree-j part of Y. No higher orders change. Thus at each stage the discrepancies are a binary linear system with a known multiplication matrix. The [checker](check_sparse16.py) verifies full column rank at every system reached, rejects inconsistent systems and tries both constants at the end.

There are just three possibilities up to affine coordinates after imposing wt D≤536. The last column uses the unnormalized Walsh transform.

| wt E | wt D | Walsh absolute sum |
|---:|---:|---:|
| 12 | 232 | 14816 |
| 16 | 288 | 16416 |
| 16 | 348 | 20752 |

Each last entry is an upper bound on Σ (−1)^D v since all normalized Fourier coefficients of v have modulus at most one. Every entry contradicts (1). Since w is divisible by eight, the assertion follows.

## Reproduction

Use GNU C++17 with assertions and Python 3.10 or later with NumPy in the directory containing check_bal10.py. No solver is needed.

    g++ -std=c++17 -O3 check_sparse16.cpp -o /tmp/sparse16
    /tmp/sparse16 | python3 check_sparse16.py
