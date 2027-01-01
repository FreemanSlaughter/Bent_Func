# Excluding the matrix line through zero at balanced weight

At polar rank eight and weight 1024 suppose both free pair coefficients vanish and the matrix variation has dimension one. **The F matrix cannot attain zero.** This removes all 95 such rows of the [first comparison](bal_line.md). Neither claim concerns lines with F missing zero.

Keep the notation of that comparison. Use the eight variables x=(y,t), with seven residual bits y, free bits u,v and graph bit z. Write

    T=q+z,    F=A+zH₀+u(M+tz)+vR.

Here A has fourth part Γ(q), the divided square, and M,H₀ have degree at most two. The first comparison gives R=0 or a minimum quadratic of weight 64 supported in one t half. J has the same shape with new coefficients and its own origin for t. Its analogue of R is written S. Corresponding labels differ by affine functions, and the two constants have the same fourth part.

Use Q for the polar of q in y, of rank six, and C=Γ(Q). Use U,H,V for the residual polars of M,H₀,M+H₀, respectively. These are the same for J. We may interchange H,V by adding z to u. This preserves T and the projection counts. A type ik records the half-ranks before and after adding Q. Write m(i)=64−64/2ⁱ for the seven-bit weight minimum. Prices have ceiling 6256 as in the [balanced comparison](balvar8.md).

## Exterior bounds

Write g(f) for a lower bound on the weight of a word of degree at most four on y with fourth part f. Use zero for f=0 and otherwise

    g(f)=2+2 rank(ℓ ↦ f∧ℓ on linear forms).

Indeed on the support the affine evaluations are self-orthogonal since 4+2<7. Their dimension is at least one plus the stated rank. Any affine word vanishing on the support has linear part in the displayed kernel by multiplication. For a sixth part f use g₆(f)=2 if nonzero and zero otherwise, by minimum distance.

The [verifier](check_detline1024.cpp) tabulates separate minima of the following six bounds for each type triple of P,D,P+D.

    g(C+PD),   g(Γ(P)+PD),   g(C+Γ(P)+PD),
    g(C+QD),   g₆(P(C+QD)),   g₆((Q+P)(C+QD)).

Number the first six coordinates as three pairs, with the seventh radical. Take all 2²¹ possibilities for P modulo a group preserving Q. The code joins each polar to its transforms by the symplectic transvections on the first six covectors with directions of masks 1,2,4,8,16,32,5,20 and by adding the first covector to the seventh. All these changes preserve Q. This gives 23 representatives, without requiring that the group be the entire stabilizer. Try all D in Gray order. The seven rows used for g are the five-forms f∧ℓ indexed by complementary two-subsets. The same table supplies the permitted type triples.

## The two classes of J

Write j=wt(J)/8. For now fix v, using wt/4 on this slice, so the two slices are averaged. The zero class of J contributes

    j₀ = (wt L + wt N + wt(L+N))/4 + wt(B on L=N=0)

where the word is B+uL+zN and L,N have polars U,H. The paired class has word B'+uL'+zN'+uz, with the same label polars, and contributes

    32+d/2,      d=wt D,     D=B'+L'N'.

Thus d≥g(C+UH). For j₀ take at least 16 by averaging four fixed-bit sections. Also take the three minima m in the formula. Use the [zero-class bounds](bal_line.md) of 22 for any type 12, 30 for any type 30 and 28 when all three ranks are two. A type 13 gives 24. Indeed at minimum weight the three avoiding hyperplanes give at least eight errors counted without multiplicity by the type 13 argument there, applied to the constant with fourth part C. A larger weight suffices directly.

Two improvements use the joint configuration of the rank-two labels.

* For types 12,13,13 take 29. Only three minimum weights need attention. The type 12 factor plane is a symplectic pair a,b on the six-dimensional quotient. All three planes share a covector, say a, and the two other planes have form a,w and a,w+b. Here w must involve the radical. Otherwise the inverse pairings for a,w and a,w+b would differ, although both pairs have type 13. Choosing affine origins, the minimum labels are products with a common affine factor, since their supports meet. On the avoiding hyperplane of this factor the constant contributes at least four errors by degree. On the other level where both remaining factors vanish, Q has rank four on four coordinates, giving at least one more. This adds five to 24.
* For 12,13,23 and 13,13,22 take 31. The two rank-two labels have disjoint factor planes. Both must be minimum to require improvement, giving a nonzero-label contribution of at least 28. Choose an avoiding hyperplane of each of these two labels in all nine ways. At least six intersections have Q of rank four. Indeed if either factor plane involves the radical there are six choices already by taking a first hyperplane retaining rank six. Otherwise rank four results whenever the two chosen normals have inverse pairing one on the quotient. The cross pairing between the two factor planes is invertible. In the first triple, adding the type 12 form removes its symplectic pair from Q. Adding the second pair restores rank six, so its projection onto the removed plane must be onto. In the second triple both planes are isotropic. Adding the first pair a,b to Q changes the inverse pairing on the second plane by the determinant of the cross pairing matrix. This follows by multiplying out the inverse of Q+ab, since a,b pair to zero. The change must be one, as adding the second pair drops rank to four. Thus in both cases each nonzero first normal has two partners. Each good intersection is a five-flat contributing at least two errors and each common zero is counted at most four times.

### A bound from the symmetric minimum

Suppose one of U,H,V vanishes. Change the paired basis so N,N' are affine. If N is nonzero the zero class costs at least 36. A nonconstant N costs 32 on one half and at least four more from the fixed-bit sections on the other half. The paired class costs at least 40 because D has top C. Otherwise translate u by an affine word to kill N' on the paired class. This does not change N on the zero class. The new constant on the eight x coordinates still has top Γ(q). Write its two sections as B₀,B₁, the zero class first.

The two words obtained by adjoining B₁ to B₀ or B₀+L both have top Γ(q), since the difference has degree at most three. The sum of the two class prices equals

    32 + (wt B₀ + wt(B₀+L) + wt B₁)/2.

If both eight-bit words have weight at least 54 this gives 59+j₀/2. Otherwise by the [small-weight classification](quartic8.md) one has weight 46, so the bound is 55 plus half the weight of the other seven-bit section. That section is a hyperplane restriction of the [symmetric minimum](sym1024.md) plus a quadratic of the nonzero residual label type, or type 03 when all vanish. The minimum resulting weights are

| Type |03|12|13|21|22|23|30|31|32|33|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Weight |16|22|30|24|30|38|30|30|36|42|

The routine hyper checks both levels at each of eight possible nonzero normal weights, using symmetry under coordinate permutations. It puts each hyperplane in paired coordinates, tries all 2²¹ polar corrections and uses a Walsh transform for every affine correction. The minimum of the two resulting price bounds is valid also for N nonzero.

## Charges from F when R=0

On each class let K be the inactive u label M+tq and E=A+qH₀ the inactive constant, with fourth part f=C+QH on either class. Let p₀,p₁ be the two label weights, s=128−p₀ and l=128−p₁. Let e₀,e₁ count E ones at zero label and put e=e₀+e₁. Their respective floors are g₆(Uf), g₆((Q+U)f), using the product with 1+K. The two sixth parts sum to QC, the six-volume, giving e≥2. At zero label weight take g(f). When U=H=0 and p₀=64 take e₀≥4 by the restriction of C to a hyperplane.

There are n=s+p₁ active zero labels. Use

    56j + 14(p₀+p₁) + 28e
        + max(0,c₀−36e₀,chord(n),Jensen) + max(0,c₁−36e₁).

The chord bound is from the [global test](balzero9.md). Writing a,b for 2 to the half-ranks of H,H+Q and c,d for V,V+Q, the [class replacements](balvar8.md) give

    c₀=max(16s−64(a+c), 18s−128a−256),   c₁=18l−64(a+b+c+d).

For c₁ only the restricted replacement is used. It concerns the nonzero active label on the paired class and can be added to all the zero-label estimates here.

For Jensen take the active zero-label indicator with its true sign and consider its eight-bit unnormalized transform. Its scalar product in the original coordinates with the sign of H₀ restricted to the s positions is s−2e₀. The transform of this latter test occupies a fraction at most η=min(1,(a²+c²)/128) of the frequencies, by expansion into two quadratic signs on the first class. Use η=1/s when U=H=0 and s>0, by restriction to a flat. Put r=max(0,s−2e₀). When s>0 and r²>s n η use

    Jensen = 16n−128√(ηr²/s)−128√((1−η)(n−r²/s)).

Otherwise use zero. Indeed at least 256r²/s energy lies on that fraction by Cauchy and the total energy is 256n. Applying Cauchy separately to the two parts bounds half the absolute transform sum by the two subtracted terms. The bound increases with the allowed fraction and decreases with forced energy above the proportional share. Round both subtractions up.

## Simultaneous first differences for R=0

Fix v and work in the [parity notation](gram8.md). On each t class write the u coefficient in X modulo sixteen as

    4(M+tz)+8(D'+zY₀)

with integer addition in the first bracket. D' has fourth part Γ(U) and Y₀ is quadratic or lower. Its polar Y is common to the two classes and also occurs in the corresponding uz coefficient in Z−r. This uses the integer coefficient divisibilities as in the triangle calculation. In particular a change of t origin in J can change the leading multiple of four in this coefficient but cannot change the residual polar.

Write m(P) also for m evaluated at the half-rank of P. Take

    o₀ = max(0,(m(Y)+m(Y+U)−p₀)/2),
    o₁ = max(0,(m(Y+V)+m(Y+H+Q)−p₁)/2),
    ν  = g(Γ(U)+UY).

On t=0,K=0 the active and inactive u differences differ by Y₀, with the inactive test available when E=0. Thus at least o₀−e₀ parity points occur, by adding the weights of Y₀ and Y₀+K. On t=1 use the [simultaneous differences](gram8.md) with V' = D'+M+MY₀ and O=1+M+H₀+Y₀. They give at least max(ν,o₁)−e₁ points by applying the same weight argument to O,O+K and using the fourth part of V'.

The active difference also has the respective sixth parts Uf,(Q+U)f by the [first difference rule](balzero6.md). Hence the X count is at least

    max(2, g₆(Uf)+g₆((Q+U)f), o₀+max(o₁,ν)−e).

If U=0 and p₀=128 add eight to the active floor of two. On t=0 the active label is then one, and the difference has fourth part C plus a Q multiple, nonzero by multiplication by Q. The paired half still gives two.

If U=H=0 and p₀=64, also take min(6,16−e). Indeed a nonzero Y₀ on the six-flat of zero label gives at least sixteen ones there. Otherwise on the parallel six-flat of label one, Y₀ is affine. The active difference on this flat has fourth part the restriction of C and so gives four more points beyond the two on the paired class.

### The Z charges

On the zero class let Y' be the mixed coefficient after division by eight. At L=N=B=0 any one of Y' forces a parity point. Averaging the weights of Y',Y'+L,Y'+N,Y'+L+N therefore gives the additional lower bound

    max(0,(m(Y)+m(Y+U)+m(Y+H)+m(Y+V))/4−j₀).

On the paired class use the [triangle of zeros](gram8.md). The pairs of fourth parts for the three edge words and their sums with the discrepancy are, in either order,

    Γ(U)+UY,   Γ(U)+C+U(Y+H),
    Γ(H)+HY+C, Γ(H)+H(Y+U),
    Γ(V)+VY,   Γ(V)+C+V(Y+H).

Let tᵢ be the sum of the two g bounds on row i, using the separate minima in the exterior table. Add ceil(Σ max(0,tᵢ−d)/4) parity points. This follows by bounding each edge weight on D=0 by half the sum of the two weights minus d/2, then dividing by two since a triangle has at most two disagreeing edges.

These estimates apply at either fixed v. Charge 24 per point for X and Z together, which amounts to using twice the cheaper slice for the combined bound including j. Initially use the separate floors on j₀ and d. If the symmetric bound increases the floor on j by h, subtract ceil(3h/2) from the combined Z count, keeping the result nonnegative. Indeed an increase in j₀ can recover at most one parity point per unit, and increasing d/2 by one can recover at most 3/2 before rounding. All class prices here are integral by degree and the weight formulas. Each further unit of j costs 56 and can save at most 48.

The routine price enumerates types of H,V and the four forms Y,Y+U,Y+H,Y+V, imposing all six relevant type triples from the table for these four choices. It minimizes over all e₀,e₁ subject to their bounds.

## A nonzero R

Now R is supported in one t class and is nonconstant affine there. The same is true of the slopes of S in the sense that they differ on the two classes, since the labels differ by affine terms. In the following J estimates the classes use J's own t origin. If S is nonzero on the paired class, the paired price is at least 48. If S is nonzero on the zero class, its price there is at least

    32 + max(4, Σ m(max(0,i−1))/8),

summing over the three half-ranks of U,H,V. Indeed a nonconstant affine S costs 32 on its one set. On its zero hyperplane the fixed-bit sections retain a fourth part, and each label rank drops by at most two. The sum formula for nonzero labels applies on these six bits. A constant one costs 64 outright. Take the smaller of the first alternative added to the previous zero-class floor and the second added to the paired floor 32+d/2.

For U=H=0 take at least 66 overall. If S is nonconstant on the paired class then on its zero hyperplane the completed discrepancy retains the restriction of C since the two paired labels are affine there. Thus four discrepancies occur, adding two to 48. A constant one on that class or a nonzero S on the zero class already suffices.

On F try both locations of the support of R, requiring the half weights of P=M+tz and P+R to agree on the other class and to differ by at most 64 on the chosen class. Let s,l now count the zeros of the full inactive label pair on classes 0,1. Subtract half the sum of the three inactive projection weights from 128 on each class. The active zero count n is s+128−l minus 64 if R is supported on class 1. Use the same e floors on the class where R vanishes and zero on the other. The charges apart from 56j are at least

    14(256−s−l) + max(28e₀+chord(n),7c₀/9) + max(28e₁,7c₁/9),

where eᵢ here denote the floors. This absorbs the unknown errors as in the balanced comparison. The restricted replacements still have the same bounds since R is affine on each class.

Finally add 12 per active parity point. The previous sixth-part argument applies at each fixed v, giving at least four points in total. Take at least sixteen if the active u label has rank at least four on the class supporting R. Indeed there the active mixed coefficient contains the product of this label with R. On the other class that product is zero. The remaining term in the mixed coefficient has a common cubic top after substituting z=1+q, so adding both restrictions gives a cubic with nonzero top by injectivity of multiplication by a rank-four or higher polar on linear forms.

When R is supported on class zero and U=H=0, take at least eight active points. Use the v difference at fixed u. After removing 4R from the v coefficient of X its next bit is cubic or lower before graph substitution because R has rank two globally. On class one the active difference therefore has fourth part Q times a quadratic polar. If nonzero this gives eight outright. Otherwise on class zero and R=1 the difference has fourth part the restriction of C, as the same Q multiple occurs there and the sign contributes the constant of F up to lower degree. The six-flat has polar rank at least four, giving four points per u.

## Reproduction

Run with assertions enabled. The second program reads the first program's projection rows.

    g++ -std=c++17 -O3 -march=native check_bal_line.cpp -o line
    g++ -std=c++17 -O3 -march=native check_detline1024.cpp -o detline
    ./line | ./detline

Of 95 rows, 65 have R zero and 30 have nonzero R. The minimum comparison price is 6270, exceeding 6256.
