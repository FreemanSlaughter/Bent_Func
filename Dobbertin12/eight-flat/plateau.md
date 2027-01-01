# An eight-flat obstruction for balanced twelve-variable functions

Suppose f is balanced on F₂¹², with Walsh peak at most 72. It cannot agree off an affine eight-flat A with a bent function b whose restriction to A has Walsh values 0,±64.

Translate A linear and use coordinates F₂⁸ × F₂⁴, A={y=0}. Let g=f|A, c=b|A. Each W_c(a) is the average of W_b(a,t) over t. Thus on S=supp W_c (size 16 by Parseval) W_b(a,t)=W_c(a) identically, while off S both signs occur. Since W_f(a,t)=W_b(a,t)+W_g(a)-W_c(a), balance forces 0 in S and W_g(0)=0. Also |W_g|≤72 on S and ≤8 elsewhere. Put w=W_g/8. Then sum w²=1024.

For T an arbitrary linear 6-space in F₂⁸ or T=F₂⁸, sum over T minus S of w² is at most 3|T|/4. Indeed W_g/4 is integer by balance and mod 2 is a linear form. This follows by expanding (-1)^(a·x) as a product of (1-2a_i x_i) with the sign of g as coefficient. If that form is nonzero on T, half the w are half-integers, hence off S contribute at most 1/4 apiece, while the others contribute at most 1. If it vanishes on T use coordinates on T in the same expansion. All coefficients are divisible by 8 as all values are (finite differences), and terms of degree at least three are divisible by 16 (degree three uses the even number of points solving three independent equations). Thus w mod 2 has degree ≤2 and vanishes at zero. Its weight is at most 3|T|/4 by the Reed–Muller minimum distance applied to its complement.

Call p in S minus zero critical if some 6-space T has S ∩ T={0,p}. More generally for any 6-space T with |S ∩ T| even,

    sum over p in (S ∩ T) minus zero of (8-|w_p|)² ≥16.     (*)

Indeed the character sums over T of w are multiples of 16 (8 times a sum of four signs). Subtract 8 sign(w_p) at each of the odd number of nonzero positions of S ∩ T, taking sign(0)=1. Each character sum becomes an odd multiple of 8. Parseval yields sum of squares at least 64 and the off-S contribution is ≤48. Thus every critical point has |w_p|≤4. In particular there are at most five critical points since the total loss sum over p in S minus zero of (81-w_p²) is at most 15·81+192-1024=383, and each costs ≥65.

For signs s_p=W_c(p)/64, their character sums on S are ±4 by inversion. Consequently for every linear form l, the sum of s_p over l(p)=1 is divisible by 4. For two forms the sum over their simultaneous 1 values is even (use their sum). Thus all hyperplane and codimension-two linear sections of S have even size. In particular the xor of S ∩ H vanishes for every hyperplane H (test all linear forms on this section).

Let F(x)=sum over p in S of (-1)^(p·x). Any negative value corresponds to a hyperplane section size below 8. This must have size 4 or 6 since the xor vanishes and it contains zero. For size 4 it is a 2-space L. For size 6 its five nonzero points form a circuit (the only dependence is the full sum, since otherwise the complement or the dependent subset has ≤2 elements). In either case every nonzero point of that section is critical. Assign the value 0 at that point and 1 at the other nonzero points via a linear form on H.

A size 6 section B is impossible. It would exhaust all critical points, so every negative section would have to equal B (no plane lies in B). But the Fourier transform of the indicator of B takes a negative value, as B contains zero and is not a subspace. Indeed, any indicator containing zero with nonnegative Fourier transform is a subspace indicator by equality in the triangle inequality at all members. If B=S ∩ x^⊥ its transform at y is (F(y)+F(x+y))/2. Negativity would force y or y+x to annihilate B and the transform there to equal |B|, a contradiction.

Two different negative sections L,L' would be planes meeting in a line since at most five critical points exist. They exhaust all five, and no third plane fits in their union. Write x,x' for their normals, U=L+L', C=S minus (L union L'). For y annihilating U,

    F(x+x'+y) = −2 + sum over p in C of (-1)^(y·p).

It is nonnegative as its zero section contains neither L nor L'. Thus the sum over C is at least 2 for all y, strictly larger at y=0. Its average is |C ∩ U|≤2, impossible.

If there is just one negative section L, take a normal x. For any y not annihilating L, both F(y), F(y+x) are nonnegative and their sum is zero by the formula for a section. Thus S is a union of L-cosets. It has the form L and three more cosets independent modulo L, as otherwise S is a subspace, with no negative coefficients. Choose one point in each other coset arbitrarily. Their span extends to a 6-space complementary to L. Its intersection with S contains exactly the three chosen points and zero. By (*) the sum of the minima of (8-|w|)² on these three cosets is at least 16. At least one coset has all four |w|≤8−sqrt(16/3). Together with the three critical points in L this gives loss at least 3·65+4·(81−(8−sqrt(16/3))²)>383.

If no negative section exists, S is a 4-space. Every 2-space in S occurs as S ∩ T for some 6-space T. Thus (*) holds on each triple a,b,a+b of distinct nonzero points of S. Call a point small if |w|≤5.5. Every triple has a small point, since w is half-integral and three terms (8−|w|)² with |w|≥6 sum to at most 12. The other points form a sum-free set and number at most eight (translation by one of them gives a disjoint set in S). Each small point costs ≥50.75, so there are exactly seven small points. Of these at most one has |w|≤4 since 2·65+5·50.75>383. All eight remaining points have |w|≥7 since 7·50.75+(81−6.5²)>383. Hence any two of those eight have a sum with (8−|w|)²≥14, so |w|≤4 by half-integrality. Fixing the first point gives seven distinct such sums. This contradiction completes the proof.

Related work. Daniel Ayomide Shittu, Nonlinearity Barriers for Flat Modifications of Bent Functions, https://doi.org/10.5281/zenodo.25400268, already treats the subspace case. The argument above gives a separate proof of this case at n=12 and extends the obstruction to arbitrary Walsh supports of the indicated plateaued restrictions.
