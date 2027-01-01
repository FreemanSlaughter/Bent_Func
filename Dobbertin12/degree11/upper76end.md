# Excluding the p=0 endpoint by two contractions

This finishes the [case c=76 at w=960](upper76.md). The only remaining type at that weight is even with p=512. The key is that a section of size 38 with extremal evaluation rank has very restricted two-coordinate projections.

Work first over the algebraic closure of the binary field. Use the notation J,P,Q,t,s of the [contraction argument](../spectral/odd.md). By [the stronger bound](upper76.md) and c=76 we must have t=10, s=8 and pair flattening ranks exactly 26 for J and 16 for P. Indeed 12 plus the first rank is at most 38, and that rank is at least t plus the second, which is at least 2s. Also dim C(Q)≥2, where Q is the radical-free three-form on the eight-dimensional quotient.

## Classifying Q and P

Use the same endomorphism argument as in [the seven-dimensional lemma](upper76.md). A nonscalar element of the centroid with more than one eigenvalue gives a splitting, necessarily of dimensions 3 and 5, since a three-form on four variables is never radical-free. A radical-free three-form in five variables is dual to a rank-four pair, giving the first normal form below. Otherwise subtract the eigenvalue and take the last nonzero power to obtain a square-zero map N of rank three or four. Rank four is impossible because the associated three-form would have support dimension four. In rank three, put K=ker N and U=im N. As before Q(U,K,−)=0 and contractions by U give all two-forms on the three-dimensional quotient by K. Use a,b,c as coordinates on that quotient, x,y,z on U and e,f on the two remaining coordinates of K. By adding linear forms to x,y,z, absorb all terms outside xbc+yac+zab with at least two of a,b,c. The remaining term is ef times a nonzero form in a,b,c by radical-freeness. Change basis to take this form as a, adjusting x,y,z accordingly. Thus the two possibilities are

    Q = abc + xyz + xef,       Q = xbc + yac + zab + aef.

In each case C(Q) is spanned by Q and abc, as checked below. On the ten-dimensional space of P, the two-dimensional radical of the original three-form contracts P onto C(Q), by the maximality argument from odd.md. Hence for suitable coordinates u,v we have

    P = uQ + v abc + T,

with T on the first eight letters. If a pair combination on those letters kills Q by contraction, it kills abc too. The resulting contraction of P is the contraction of T. On two such combinations T must vanish. Indeed in the pair flattening of P, the pairs involving u against the original eight have zero mutual block and rank eight against the remaining pairs. Eliminating that cross block and its transpose already uses rank 16. Thus the pairing on the kernel of the cross block vanishes. The check below says every admissible T is a sum of linear multiples of Q and abc. Absorb these into u,v.

The first case now splits P into a four-volume on a four-space E and a four-form supported on a complementary six-space F. This cannot be a contraction of J. Recall that J is dual to the divided square of A. On the ten-space dual to this contraction, the divided square of the restricted cubic form would be dual to P, hence a six-volume on the six letters of F plus the volume on E times a nonzero pair on F. Here the same space labels denote the complementary coordinate groups in the dual basis.

To see the contradiction, split the cubic on F into two complementary triples over the algebraic closure by the [six-variable argument](../spectral/minimum.md). The terms with one, two and three letters of E in its divided square all vanish. As in that argument, the coefficients of the cubic on single E letters are mixed pairs in the two triples, and those on two or three E letters vanish. Indeed at degree two in E the products of mixed pairs have bidegree (2,2), separate from the terms with one triple, forcing the coefficients on two E letters to vanish and all pair products to vanish. Degree three in E then forces the scalar coefficients on triples of E to vanish. Consequently its divided square cannot have any term with four E letters.

## Finding a binary section

We are left with

    P = uxbc + uyac + uzab + uaef + vabc.

Write J = dP + S with S on the ten original coordinates. A combination of pairs killing P paired with a combination of triples killing P must give zero against S. Indeed the rows involving d and columns involving d have zero common block and cross ranks 10 and 16. Eliminating those blocks uses the full rank 26, just as above. The linear check gives, after adding a linear form to d,

    S = abcu L,     L in the span of y,z,e,f.

Use coordinates B=(a,b,c,u) and X=(x,y,z,v), ordered so that P is the sum of each X letter times the complementary triple of B, plus uaef. Identify the two coordinate groups by their order. There is a **binary** direction h with

    d(h) ≠ 0,       d(h) + L_X(B(h)) ≠ 0,

where L_X is the part of L on X. Indeed both are nonzero linear forms over the extension field. Each cuts out a proper binary subspace among the original binary vectors, and two proper subspaces cannot cover that space.

On the quotient by h the form obtained by contracting J by h still has the displayed type of P. In detail, normalize h by d(h) and use d=0 as a complement. The additional term from S is a multiple of abcu plus

    (contraction of abcu by B(h)) L / d(h).

Thus the new four X letters, modulo B,e,f, are obtained by a rank-one update of the identity with determinant 1+L_X(B(h))/d(h), nonzero. A multiple of abcu is absorbed into those letters as well. This proves the assertion. In particular this binary contraction has support dimension ten and pair flattening rank 16.

Choose a binary vector j in this ten-dimensional quotient for which a(j),u(j) are not both zero. This is possible by the same spanning argument. Contracting the new P by j has support dimension eight, with radical spanned by j and a nonzero vector in the X directions alone. Indeed select a basis of the four B directions starting with the B component of j. On the complement to j given by the last three B directions, the X directions and the e,f directions, the contraction contains all three pairs of the three remaining B letters against three independent X letters. It also contains ef times a nonzero B letter from the contraction of ua, plus terms using at least two B letters. The three paired X coefficients force the B component of every radical vector to vanish. The ef term then forces its e,f components to vanish, leaving precisely a line in the X directions. For descent take the unscaled contraction by h in the original binary basis. Normalizing by d(h) preserves all kernels and ranks. The contraction by j is therefore binary in this basis, so choose any binary k completing j in its two-dimensional radical. Thus k is a multiple of j plus a nonzero X direction over the extension. Of k and k+j one has nonzero B component and the other has zero B component, as we now justify.

In fact the line in this radical consisting of pure X directions is intrinsically the locus where contraction of P has support dimension at most three. Every nonzero pure X direction gives a single three-volume. Every vector with a nonzero j coefficient gives dimension eight by the same argument as for j. The line is therefore invariant under binary Frobenius. In binary coordinates normalize any nonzero entry of a generator to one. Frobenius must fix that normalized vector, which is consequently binary. Choose k to be this vector. Then j and j+k both give support dimension eight.

## The contradiction on 38 points

Restrict C to either level of the normal h. The sixth part on this ten-flat is dual to the binary contraction P just found. On its support the constant and ten coordinate evaluations are independent, since a hyperplane containing it would give a radical direction of P. They are orthogonal to all quadratic evaluations by degree. The Gram matrix of the squarefree quadratics is the pair flattening of P of rank 16. Thus the support has size at least 2·11+16=38. As the two sizes sum to 76, each has size exactly 38, and the radical of the evaluation span through degree two consists precisely of the affine evaluations. This follows by the dimension inequality for a subspace and its orthogonal complement in the ambient 38-space.

Treat j and k as linear coordinates on the ten-flat, choosing an origin. The product jk has zero Gram row by the choice of k. Hence on the support it equals an affine function with slope l. Multiplying by j and using j²=j shows jl is affine there too, so contraction of P by the pair j,l is zero. Thus l is in the binary span of j,k. The identity for jk therefore forces at least one of the four cells in the j,k projection to be empty.

This is impossible. Each further cut by j or j+k has nine variables and sixth part dual to a three-form of support dimension eight. On each side the affine evaluations are totally isotropic by degree and have dimension at least nine by pairing with the quadratic evaluations, as in the [nine-flat argument](../spectral/cubic.md). Thus each side contains at least 18 points, so the corresponding indicator coefficients have magnitude at most two. At k the three-form has support dimension three, giving at least eight points on each side and magnitude at most 22. Each projected cell therefore contains at least (38−2−2−22)/4=3 points, the contradiction.

## Linear checks

Run [check_upper76end.py](check_upper76end.py) with Python 3.10 or newer and assertions enabled for [the transcript](upper76end_checks.txt). All matrices have binary entries, so the ranks are unchanged over the algebraic closure. The checker generates contraction kernels by elimination. For C(Q) it annihilates products of single directions and the pair kernel. For T it annihilates products of two members of the pair kernel. For S it annihilates products of members of the pair and triple kernels. In each case it verifies that the stated span satisfies all equations and has dimension equal to the nullity. No classification library is needed.
