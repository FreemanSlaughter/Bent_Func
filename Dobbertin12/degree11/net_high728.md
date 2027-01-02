# Defect bounds on all twenty quadratic section models at weight 728

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

For the [twenty models](net728.md) indexed from zero, the even defect satisfies **D≥348**, with D≥350 on rows 13,15,16. The argument also applies to arbitrary lower terms of the odd phase. These are necessary conditions on a putative balanced solution.

Use the notation and [local Walsh bounds at 712](n1_high712.md). The eleven coordinates split into an eight-bit core and three labels z. The residue T vanishes at label zero and has polar P_z on each section, linear in z. Write J+P_z for the phase polars. The section fourth parts of B and C respectively are

    K + Γ(P_z),     K + Γ(J+P_z).

Let r,h be the ranks of the [two moment matrices](full704.md#the-residue-side) on the inactive support of B. They depend only on T, since the correction to its second binary digit has degree at most four. Here r>0 and b≥β=2h−r. The sign cost and the even defect satisfy

    Σρ/8 − 3c ≥ 128+4D,      D ≥ 319.5+3b/4,      D even.

## Excluding K=0 without enumerating the phase

In the [table](net_high728_checks.txt) all β are at least ten, so D≥328. For K=0 the upper bounds on the left sum on individual sections are 64,128,184,176,127 as the polar rank ranges over 0,2,4,6,8. Since 128+4D≥1440, any rank outside 4 and 6 is impossible.

A simple identity bounds the number N of rank-six sections. Namely

    Σ_z Γ₃(J+P_z) = Σ_z Γ₃(P_z).

The coefficients are cubic in the three labels and summation over the binary field extracts the full cubic coefficient, independent of J. After duality on the eight-bit core the right side gives the matrix Ξ dual to the third divided power of the cubic part of T, extended by zero on the three label directions. Indeed every cubic monomial has exactly one label coordinate, so taking three disjoint triples uses all labels. The same matrix is the affine evaluation Gram matrix up to zero rows and columns, by extraction of complementary moments of the ninth part of (1+T)B. Its rank r is also checked directly.

Each rank-four term contributes zero to the left side. Each rank-six term contributes a volume whose dual has rank two. Therefore 2N≥r and

    128+4D ≤ 8·184−8N,      D ≤ 336−r.

This comparison works unchanged at other weights whenever D≥328. At 728 it contradicts the defect floor from β in all rows except 9 and 10, where r=8 and D=328. There N≥4 gives c≥4·16+4·32=192. The phase sign transform is divisible by 32 because every section has rank at most six. Its quotient modulo two has polar Ξ of rank eight and thus weight at least 960 by the [spectral bound](../spectral/cubic.md). This gives

    576 ≤ 3c ≤ e ≤ 1920−7D/2−960/4 = 532,

which excludes those rows too.

## The zero section and the extra cost

For K nonzero the zero section of B has weight at least 16 and is inactive. Removing it preserves all moments through order three since its extension by zero has degree at most seven. Consequently b≥β+16, and b≥β+24 unless this section is the indicator of an affine four-flat, by the [low-weight classification](cubicfactor.md).

In the remaining case K is a volume on four independent covectors. Try each of the 200,787 four-spaces. At every nonzero label take the rank of the dual of Γ₃(P_z)+P_z K. For positive rank charge rank plus two by the Gram bound. At zero rank, only on a hyperbolic section of weight 96 and polar rank four, apply the [double contraction test](n1_high712.md). A failed test charges at least eight. Let L be the minimum sum of these charges over all the volumes. The combined bound is

    b ≥ min(β+24, 16+max(β,L)).

## The additional two units on rows 9 and 10

The displayed bound gives 34 in rows 9 and 10. Equality requires a zero section of weight 24 and just ten points outside. Each nonzero sixth part in the other sections charges its dual rank plus two, and the sum of these dual matrices has rank eight. Thus exactly one sixth part is nonzero. In both rows Γ₃(P_z) is nonzero exactly at label 6. The linear function z↦P_z K is therefore supported on at most two labels and must vanish identically.

At weight 24 enumerate the 10,795 two-spaces and the 18,228 rank-four forms in each six-dimensional quotient as in the [712 test](n1_high712.md). Exactly 324 products satisfy the three wedge equations P_z K=0 for z=1,2,4. Each fails the contraction test on at least one of labels 1 through 5. That label costs at least eight additional points. This excludes equality and evenness gives b≥36.

Run `bash verify_net_high728.sh` with GNU C++17 and Python 3 with NumPy 2. The [volume checker](net_high728.cpp) and [rank calculation](net_high728.py) reproduce the [table](net_high728_checks.txt). The two volume columns show the minimum charge before and after the contraction test.
