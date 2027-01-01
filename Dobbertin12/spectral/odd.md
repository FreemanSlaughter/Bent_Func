# Odd-residue cubic phases and the universal weight bound

Continue with cubic.md and minimum.md. Suppose that the Walsh coefficients of r are 16 mod 32, and that A^{[3]}=0. We show that w=wt(T)<1024 also in this last case.

## The divided square has no linear factor

The parity of hat(r)(0)/16 counts sets of four distinct active monomials of q covering the eleven variables. To see this, expand the sign modulo 32. Products of k≤3 monomials cover at most 3k variables and contribute multiples of 2^{11−2k}; products with k≥5 also vanish modulo 32. The only cases at k=4 consist of four cubic terms or three disjoint cubic terms and a complementary quadratic. Since A^{[3]}=0 the latter contribute zero in total. This also shows the parity is unchanged on replacing q by T, as their cubic parts agree. Hence 2048−2w≡16 mod 32, so w≡8 mod 16.

Let D=A^{[2]}. If D vanished on any hyperplane, in coordinates cutting out that hyperplane by z=0 write A=z∧B+C. Then C^{[2]}=0, so C either has a linear factor or uses at most seven variables, by the contraction analysis in cubic.md. In suitable coordinates any three cubic monomials of C cover at most seven variables. Consequently a covering by four triples cannot use just one triple containing z. It also cannot use three or more triples containing z. In the remaining case, the ten positions other than z must be covered disjointly by two pairs from B and two triples from C. Their parity is the coefficient of B^{[2]}∧C^{[2]}, hence zero. This contradicts the odd residue. Thus D restricts nontrivially to every hyperplane. Equivalently its complementary alternating five-form J has no radical, since contraction of J by a nonzero vector is dual to restriction of D to the corresponding hyperplane.

## A rank bound for contractions

Let J be an alternating five-form with zero radical on an eleven-dimensional space. Then the bilinear flattening of J on pairs against triples has rank at least 22. We give a proof over an algebraic closure, where matrix ranks for the original form are unchanged.

For an alternating form P, its support dimension means the rank of x ↦ i_x P, equivalently the dimension after quotienting by its radical. We use the following elementary fact. If P has zero radical and a contraction Q=i_v P has maximal support dimension s, put U=rad(Q) in the original space. Then for each u in U,
    i_u P descends to an alternating form R on the quotient by U,
    and every contraction of R is a contraction of Q.
Indeed for every w the matrix x ↦ i_x i_{v+t w} P has rank at most s for all scalars t. Its first-order term maps the kernel of the constant term into the image of the constant term. This follows by choosing bases reducing the constant matrix to an identity block with zeros elsewhere and taking the coefficients of t in the (s+1)-minors. Thus i_w i_u P is in the image of x ↦ i_x Q, as claimed. These contractions vanish upon inserting another member of U, proving descent.

For a radical-free k-form Q denote by C(Q) the vector space of k-forms R whose contractions belong to the contraction space of Q. Each R determines a linear map A via i_x R=i_{Ax}Q, by injectivity. If Q has a contraction i_y Q with radical dimension h<k, then dim C(Q)≤h. Indeed Ay lies in that radical by alternation of R. If Ay=0, alternation gives i_{Ax} i_y Q=0 for all x, so the image of A lies in this radical. But rank A is the support dimension of R and is at least k for any nonzero R. Thus evaluation at y is injective. In the setting of the preceding paragraph, these facts give dim U≤dim C(Q) on the quotient because u ↦ i_u P is injective.

Choose P=i_v J with maximal support dimension t, quotient by its radical, and then choose Q=i_w P of maximal support dimension s. Necessarily t≥s+1. We claim s≥7. Otherwise Q, after quotient, is a radical-free three-form on at most six variables. Its maximal contraction has radical dimension at most two. Indeed this is immediate for a contraction of rank ≥4, and if all contractions have rank ≤2 then Q is decomposable and has support dimension three. For the latter assertion write Q=a∧b∧c+C from a rank-two contraction, with C independent of a. The contraction along b contains a∧c, so C has no terms involving b without c; similarly for c. Absorb the remaining bc terms into a. A term of C away from a,b,c would give a rank-four contraction by adding an appropriate direction to the direction a.

Now dim C(Q)≤2, giving t−s≤2. The same dimension bound applied to the four-form P gives dim C(P)≤2 since its contraction Q has radical dimension t−s≤2. Hence 11−t≤2, contradicting t≤s+2≤8.

Finally, the pair-against-pair flattening of P has rank at least 2s. In a basis starting with the direction w, the pairs containing w give a zero diagonal block and a cross block of rank s from Q. Similarly for the pair-against-triple flattening of J, the rows containing v against columns not containing v give rank t, and the rows not containing v against columns containing v give the pair-against-pair flattening of P. The remaining block with v in both is zero. Thus the desired rank is at least t+2s≥8+14=22.

## Application to the defect support

On S=supp(H), the constant and eleven coordinate evaluation vectors are independent. Otherwise H would be supported on a hyperplane and its leading form D would be divisible by that hyperplane's linear equation, which we excluded. They pair to zero with every squarefree cubic evaluation vector by coefficient extraction, since H has degree six. Pairing the quadratic evaluation vectors against the cubics gives exactly the pair-against-triple flattening of J. Hence the constant, linear and quadratic evaluation vectors span a space of dimension at least 12+22=34. They are pairwise orthogonal since 6+4<11. Thus wt(H)≥68 and d1≥51.

If w≥1024 then w≡8 mod16 forces w≥1032. Consequently d0≥1+(7/16)·1032=452.5. But d0 is even, since m=1024+d0/2 is integral, and therefore d0≥454. The odd spectral bound d1≤448−7d0/8≤50.75 is impossible.

Combining with the preceding cases gives w≤1016 for every genuinely cubic phase.
