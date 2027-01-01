# A shared coefficient on a varying line at weight 1088

Continue the [first comparison](mv8.md) and [case where F misses zero](off1088.md). With J meeting zero we reduce 400 projected rows to **27**. With J missing zero we reduce 273 to **24**. The [subsequent comparison](rank8complete.md) excludes all 51.

## Coordinates and prices

With index variables (t,y) for seven residual bits y and internal bits u,v,w, write

    F = tuv + Mᵤu + Mᵥv + M_w w + A,
    J = u((t+c)v + εw) + Lᵤu + Lᵥv + L_w w + B.

Here ε is the J offset. M and L are quadratic or lower and differ by an affine vector. T has weights n₀,n₁ equal to 64 and 72 in either order on t=0,1. Its residual polar Q is the sum of three pairs with radical coordinate z. Choose coordinates so the full polar is Q+tz. The common fourth part of A,B is Γ(Q+tz)=C+tzQ, for Γ the divided square and C=Γ(Q). Using t+c for the class bit in J preserves the residual polars and the slopes of the label differences between halves.

Use [the ceiling 3264](mv8.md) and [parity charges](gram8.md). On an affine internal cell the nonzero-label indicator costs fourteen in J and its disagreement with T costs fourteen in F. A wrong constant on a zero label costs 28 in J or on inactive F. On a paired cell with labels P,R, radical label λ and completed constant D=A+PR or B+PR charge 7+7λ+14(1−λ)D in J and on inactive F. On active F use 5(1−λ) from the zero frequency.

Retain six per active parity point of π=(X−2(−1)^F)/8 mod 2, or per parity point of X/8 on inactive F=0 or (Z−r)/8 on J=0. The parity over the eight internal values on active F is 1+K on t=0 and λ+K on t=1 with K affine.

## Enumerating labels

Use masks 1,2,4 in w,v,u order. On t=0 a scalar row ik.p.n records half-ranks before and after adding Q and weights on T=0,1. The half-biases 64−p−n and 64−n₀+n−p are zero or ±64 divided by two to the corresponding half-rank. Write m(i)=64−64/2ⁱ. Test count triangles with perimeter at most twice the part size, and rank triangles after adding T to zero or two entries of each triple summing to zero. At rank equality the two smaller polar images split as a direct sum. If both words are biased, each depends only on its image coordinates, so their normalized biases multiply to that of the sum. When adding one or three copies of T gives half-rank sum three, three nonzero biases must likewise multiply to the bias of T. Use the same test on a word and its translate by T.

The number of nonzero polars determines their span dimension h. Order the seven types lexicographically up to bases preserving mask 1 and, for ε=1, the set {2,3}. These transformations preserve the matrix configuration up to the class origin in J. Corrections to labels are affine. Invert the seven counts by the character transform on each part of T and require nonnegative integral group sizes. Enumerate the t=1 row for λ=M_w with the same rank pair as mask 1. Both full half-ranks of M_w on eight bits are equal to their restricted values or one higher. Require the full biases to have the indicated magnitudes or vanish, with no vanishing at full rank.

For K constant on each class minimize the two active parity counts directly. Otherwise charge at least 24 points on t=0 and enumerate λ+K by the same scalar triples on t=1. For λ=T with h≤2, or λ=0 with paired polars dependent or spanning Q, take the maximum with the [100-unit bound](off1088.md) on the paired half.

For a nonzero frequency b take its s exact active label occurrences on t=0. On t=1 take the m active occurrences of λ equal to the w bit of b, so the sign coefficient has magnitude 1/2. Use weights one and a in {0,1/32,…,1} respectively. By [Cauchy](mv8.md) the gain is at least

    18s + 9am − 128√(s+a²m).

For w bit zero add (9(1−a)−4(1−a)²−5)m. The remaining weight 1−a on the zero frequency contributes linearly to the estimate and quadratically to the correction by completing the square in the lost frequencies. Subtract the five already counted. Use at most one frequency of each w bit with positive a. All others use a=0 on disjoint groups. Round the square root cost up at scale 32 and the gain down to an integer.

## Comparisons for J

On the zero class use at least 448 by fixing the internal bits and taking two six-bit sections of weight at least eight each. Also use 7/2 times the sum of the seven scalar minima, since each nonzero label is counted four times. Freeze unused bits to apply the [one- and two-label estimates](bal_line.md) and the [joint rank-two improvements](detline1024.md). In units of 28 the floors are 22 for rank two, 24 for type 13, 30 for type 30, 28 for three rank-two projections of a plane, 29 for 12,13,13 and 31 for 12,13,23 or 13,13,22.

The paired J radicals are mask 1 if ε=0 and masks 2 and 3 otherwise. Use the minimum weight for each. For an affine radical the additional charge is at least the smaller of 448 and fourteen times the fourth-part weight floor of D. A rank-two radical and h≤2 give at least 84 extra units, or 112 for type 13, by [avoiding the supporting flat](bal_line.md). For polar Q add 28 if Q times the top of D is nonzero, by the degree-six minimum weight applied to (1+λ)D. Any paired representatives modulo the radical work. If the full half-rank i of M_w increases and ε=0, try both scalar class weights c,d of L_w from m,64,128−m with c+d≥2m(i), where m uses the residual half-rank. Replace its minimum by c in the zero-class sum, also charge at least 14c there, and use at least 896+7d on the paired class.

For ε=0, h≤1 and affine residual radical, apply the [symmetric minimum calculation](detline1024.md). A nonzero radical on the paired half costs at least 1344 there. Otherwise fix w, averaging the two choices. Write j₀ for the zero-class floor in units of 28. This floor still holds on each slice since any nonzero polar comes from the paired labels. With v the nonzero type, or 03 if none, the combined floor on each slice is the least of 76, 59+j₀/2 and 55+H(v)/2, with H given in the hyperplane table there.

## Exterior tables

The [product checker](check_detproducts.cpp) uses the [seven-variable support bound](detline1024.md) g(f)=2+2 rank(ℓ↦f∧ℓ) for f nonzero, and g(0)=0. It takes 23 representatives of a two-form P by the same explicit changes preserving Q and tries all 2²¹ choices of R. The product PR and the plane spanned by P,R are unchanged under reordering P,R,P+R. For each sorted type triple record

* the minimum of g(C+PR) and whether QPR=QC is forced or impossible,
* all possible sorted types of S,S+P,S+R,S+P+R when C+PR+QS=0.

The latter is a linear system with kernel spanned by Q. A second enumeration stores minima of g(Γ(I)+Γ(J)) by types of I,J,I+J. Products of homogeneous tops here are exterior products.

For a rank-two radical at minimum weight, the three avoiding hyperplanes contribute at least four discrepancy points each unless the top restricts to zero. The exceptional normals lie in the kernel of multiplication by the top. Thus a g floor 16 or 14 permits at most zero or one exception. Counting twice gives additional prices 84 or 56. A larger radical weight suffices on its own.

## Coupling three sets of planes

On an affine internal plane with labels P,R write the mixed coefficient of X as 8U mod 16. The coefficient on active π is PR+U. Its analogue Y from Z has the same polar by order-four divisibility of X+Z. Follow the [parallel-plane identities](plane1088.md) for the four words U+P+R+V with V=0,P,R,P+R. Test the scalar triangles for every two of these words and their sum. If the number of active toggles is p, the active weights with the first word complemented sum to the active size plus 2p. Require the individual group counts to fit on both parts, including the number d of inactive U ones at P=R=0. Write M for the sum of the four minimum weights from their half-ranks.

**Nine-variable comparison.** Use all internal planes containing w when ε=0, and the v,w plane otherwise. Adjoin the remaining internal bit to the index variables. The projection along w has doubled counts. The two other projections have both residual half-ranks increased by one since the new bit pairs with t. Their weights are twice the zero-half counts plus the corresponding part sizes on the paired half. The scalar tests now have 512 points, 272 active and T half-rank four. Use 7/2 times the sum of the three label minima in J, replacing the w minimum by 256 for ε=1 because of the extra linear bit. Charge 6d on inactive F and the maximum of 6p and the existing active parity floor. Compare that sum with any separate 100-unit floor by a maximum. For a J floor j use also

    6 max(0,M/4−j/14).

Indeed j at its actual value is seven times the nonzero-label count plus fourteen times the wrong constant count on zero labels. As in the [global argument](balzero9.md), subtracting this divided by fourteen from M/4 leaves a lower bound for Y ones where J vanishes throughout the plane. The combined expression increases with j.

**Seven-variable comparison.** When K=1 on t=0, both parallel slices of every internal plane have the same active toggle bit. The difference would be the parity over all eight values. On inactive cells the two mixed coefficients of X/8 also agree since the triple coefficient divided by eight is affine and vanishes on the active set of this half, which spans it. For H plane-zero labels and H₀ full-zero labels on the inactive part, charge

    12p + 6(d+max(0,d−H+H₀)).

Indeed at least one slice has all F values zero at a plane-zero label, unless the entire cell is wrong, which costs 28. At a full-zero label both slices are available or that same charge covers them.

For ε=0 apply the two-slice test also to J on its own zero half. Let l be half the sum of the three label minima in the plane and j the zero-half cost. Add

    6 max(0,M/2+l−j/7).

Each slice gives M/4 less half the plane nonzero-label count before accounting for constants. Across both slices subtract also twice the difference between the full and plane nonzero-label counts and twice the number of wrong full constants. This proves the estimate. Given a combined J floor, the code budgets its excess over the paired floor to j. More actual expenditure can reduce the correction by at most six sevenths of that increase. If the paired floor improves separately, only the improvement exceeding the budgeted slack is added. Use the strongest individual plane comparison. For the other choices of K the checker permits the simpler parity floors alone.

## Transfer to the paired half

Take a plane projecting isomorphically modulo w, and suppose λ is zero or T on t=1. Denote the residual polars of the two labels again by P,R, and that of the mixed word U by S. On the paired half write the mixed coefficient of X as −4+8U′ modulo sixteen. The common polar is S since the index degree after division is at most two. At either fixed w let D be the completed constant of this slice. The word E equal to D on inactive indices and the mixed coefficient of π on active indices has fourth part

    f = C+PR+Q(S+P+R).

Indeed direct expansion gives D+T(U′+P+R+constant), using the actual labels here. The change of slice has no effect on the top. On inactive indices a one costs fourteen. On active indices use twelve if internal parity vanishes, and otherwise at least 144 on the class since the parity is then a nonzero affine restriction. Use weight at least eight unless the four types of S+V pass the vanishing table. If S+P+R is zero or Q use g(C+PR). When QPR cannot equal QC, at least two ones are inactive by the sixth part of (1+T)E. When QPR always equals QC, at least two toggles occur on the affine half by the sixth part of T(PR+U).

There is a second estimate that often applies even when f vanishes. At the vertex of the paired square where both first differences of F vanish, take the two incident differences and the third edge of the triangle of equal signs. As in [the triangle calculation](gram8.md), the three edge words have tops

    Γ(P)+PS,    Γ(R)+RS,    Γ(P)+PS+Γ(R)+RS.

For example with linear coefficient 4P+8P′ in X, the first difference on the line where the other variable is P has top Γ(P)+PS by the integer lift of P. The third edge is the sum of the first two. The opposite edges on active indices are the same words plus E. Each of these six tops is the sum of two divided squares from the list

    Γ(S), Γ(S+P), Γ(S+R), Γ(S+P+R+Q).

This follows by polarizing Γ. For any matching of opposite edges with weight floors b,b′, charge 6(b+b′) across the two w slices. On active inputs each odd edge requires a separate point. On inactive inputs with D=0 both words agree, and one error suffices per slice. With D=1 the fourteen-unit charge covers both slices. The bound uses only the matching with largest total.

In J with ε=0 and affine radical, a nonzero radical costs at least 448 above baseline. Otherwise let d be the weight of the paired discrepancy. For the first three edge floors bᵢ use the greater of

    14d + 6 max(0,Σ bᵢ−2d),     14d + 12 max(0,max bᵢ−d).

The two w slices have the same discrepancy, at most two odd triangle edges each and the same tops. Both estimates increase with d, so use the floor g(C+PR). Cap at 448.

## Three mixed-coefficient tests for ε=1

Put P,R,W for the residual polars in v,u,w order. In J use the pair u,w, so both classes have the same discrepancy expression D=B+LᵤL_w. The radical bits are Lᵥ and Lᵥ+L_w on the two classes. If ℓᵤ,ℓ_w are the linear parts of their respective u,w label differences between halves, the cubic part of the difference of D is

    zQ + Rℓ_w + Wℓᵤ.

The slopes here can be read from F. The same argument works with either class origin. Use 1792 as the baseline.

* If P=W=0 and the global w half-rank is zero, the two radical labels are affine on their classes. If both vanish, D has eight-bit top Γ(Q+tz), hence weight at least [46](quartic8.md). A nonzero affine radical costs 448 and the other class costs at least 224 more. In either case use 14·46 extra.
* Suppose P=0, W has type 12, R has type 21 and R+W=Q. Suppose also M_w is biased on each class. Then ℓ_w(z)=0, since both polar images lie on the six core coordinates. Use 7·32+14·18 extra. Indeed a nonzero first radical already suffices with the second radical minimum. For the second above minimum use 7·64 and the first discrepancy minimum of eight. Otherwise split the core into the W pair and the four R coordinates. Both D tops equal the R volume. The three values of the W pair avoiding the second support give at least two D ones each on the remaining five bits. This suffices if the first D has weight at least twelve. Below twelve its weight is eight by the Reed–Muller second weight bound. The minimum word is an affine three-flat indicator, independent of z because its top is the R volume. Thus the z difference on the second class has polar R on each of the three avoiding flats, by the displayed formula. Each contributes at least six ones.
* Suppose h=3, P has type 12, the global w type is 40, and R or R+P has half-ranks summing to three. Then W=Q, ℓ_w(z)=1 and R kills z by rank additivity. Write Q=P+H with H on four coordinates. Use the radical minima 32 and 48. A larger weight gives at least 112 extra. At the minima both radicals ignore z and are minimum words on their separate blocks. Put I₀,I₁ for the z differences of D. They are quadratic or lower with polar sum R+cQ for some bit c. Their weights on the corresponding radical zeros lower-bound the discrepancy counts.

If I₀ is nonzero on the three avoiding pair values, it contributes at least eight. Indeed the three four-bit sections have common quadratic part, giving at least four each if it is nonzero and otherwise at least eight from a nonzero affine section. If I₀ vanishes there it is zero or the first radical. Then I₁ cannot vanish on the second zero set. A quadratic supported on the second radical has weight at most 24 on six bits. The only possibilities are zero, a four-flat or the radical itself. A four-flat cannot be contained in this support, since the minimum rank-four quadratic on four bits has no affine two-flat in its six ones. This follows also by writing the quadratic as a product sum on two pairs and listing its ones. Thus vanishing would contradict h=3. The product with the zero indicator has degree at most four, giving at least four ones.

Improve four to eight if R has a mixed term between the P pair and H block. The first radical cannot remove it. On the second zero set a pair product contributes on all ten core settings, and a nonconstant affine pair coefficient is nonzero on at least four of those settings by the rank-two restriction on a hyperplane. Each such nonconstant affine pair section gives two ones. Without mixed terms the first half-ranks of R,R+P differ by one and the sums of the two half-ranks agree. This gives the test in the program. Also improve to eight if QPR cannot equal QC. All forms ignore z so QPR=0 in this case. Multiplying C+QR by P gives the six-volume. Each of the three pair settings in the first class then gives two discrepancy points, in addition to the four in the second if I₀ vanished there.

## Coupling the class weights

**A graph restriction.** For any seven-bit word with top C the weight on the zeros of a quadratic of polar Q is at least two, by multiplying by its zero indicator. If the quadratic is balanced it has a nonzero z coefficient. Substitute z=Q+affine on those zeros, now using Q also for the standard quadratic word. The six-bit fourth part becomes C+QS for a two-form S. This is nonzero after multiplication by Q, so the weight is at least four. In the local comparison when every inactive label of F on t=0 vanishes, each wrong constant there can cover at most two of the six-unit charges for the mixed coefficient. Add sixteen per forced error.

**J reaching zero, M_w of full type 40.** The global polar of L_w is Q+tz. Its weights c,d on the zero and paired halves are 56,64,72 with sum 120 or 136. On the first half fix the other internal variables. Charge 14c plus 28 times the graph restriction bound. At c=64 each pair of projections differing by L_w whose half-ranks sum to three has at least one member of weight 64. Their polars ignore z and their linear terms in z are opposite. Improve the scalar sum accordingly. At d=64 if both paired polars ignore z and QPR≠QC, substitution at the paired radical zeros again gives at least four errors. Indeed the fourth part becomes C+PR+QS and remains nonzero on multiplying by Q.

If the v label has zero residual polar, put

    b=max(0,(m(R)+m(R+Q)−c)/2),

where R is the u polar and m takes its half-rank. Above 896+14c+7d charge fourteen times at least

    max(2+b,12,10+b/2).

On the zero half at least b further positions have nonzero u label at L_w=0, by adding its weight and that of its sum with L_w. On the paired half let e be the number of discrepancy points on L_w=0. The product of the paired labels has degree at most three so e≥2. If the v label on the zero half is nonzero affine it is one at at least 24 positions on L_w=0 by the quadratic hyperplane counts. This suffices as b≤28.

Otherwise set u equal to an affine extension of the v label on the paired half, with v=w=0. This gives a word on eight bits with top Γ(Q+tz) since the extension times Lᵤ has degree at most three. It agrees with the completed constant on the paired half. Add to it the zero-class indicator times Lᵤ to get a second word with the same top and the same paired half. On the zero half this toggles u, so the two words count both choices there. Let a,a′ count their errors on the zero half at L_w=0. The exact additional charge in units of fourteen is a+a′+e. We have a+a′≥b and a,a′≥2. Each of a+e,a′+e is at least ten by [the eight-bit sixth-part bound](allranks.md) after multiplying by 1+L_w. These inequalities give the claim.

**J missing zero, M_w of full type 40, P=0.** Keep the notation P,R,W of the mixed-coefficient tests. Put g=g(C+QR) using the table floor. A nonzero first radical costs 448 plus at least 392 for the second. Otherwise D₀ costs at least fourteen times g. On the second radical zeros replace L_w by the affine Lᵥ in the discrepancy. This restores top C and gives at least two errors. If the second radical weight exceeds 56 this gives at least 392+14(g+6) above baseline.

At weight 56 the second radical ignores z. If R ignores z too, a nonzero z difference of D₀ costs at least sixteen points, by the quadratic minimum on six bits. If that difference vanishes, the z difference of D₁ has polar R or R+Q. Adding the weights of this word and its sum with the second radical forces at least

    (m(R)+m(R+Q)−56)/4

more errors on its zeros. The denominator accounts for passing from seven bits to six and then counting the zero set twice. Finally if R involves z, the z difference of D₀ has cubic part Qℓ for a nonzero linear form ℓ. On the two levels of ℓ the sections differ by a quadratic of rank four since Q restricts to rank four on its kernel. Thus D₀ alone has at least twelve ones, and the combined floor is fourteen. The checker admits this possibility unless rank additivity excludes it.

## Reproduction

Run the line part of [the script](verify_determinant.sh) with argument lines1088. The [enumerator](check_detline1088.cpp) reads the product tables and prints offset, n₀, comparison cost, h and seven scalar rows. The [projection check](check_detline_counts.py) maps the 70 and 27 detailed rows back into the earlier lists, verifying membership and the 27 and 24 distinct keys. The counts use necessary conditions only. The comparison minimizes over relaxed scalar data, and realization by a common collection of quadratic forms with consistent signs remains to be tested.
