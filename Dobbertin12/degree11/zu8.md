# Weight 1024 with a z times w₁ term and affine J

Assume constant matrices and zero internal cubic, and use the [balanced cost convention](constbal8.md). Take

    F = A + w₁ M + w₂ R + z H + zw₁,     J = B + L·(w₁,w₂,z).

The corresponding x polars agree. Write q for the nonsingular form in T=q+z, C for its divided square and P=q+M. Use r for the dimension spanned by the polars of M,R,H. **No such pair exists when r≥2.** First we reduce those cases to r=2 and R identically zero. A coupled parity test then eliminates the remaining scalar labels.

## The comparison

For masks in the order M,R,M+R,H,H+M,H+R,H+M+R record the two half-ranks i,k without and with q added. A code such as 23 means i=2 and k=3. Use j=wt(J)/8. Put m(i)=128−128/2^i. The [integer check](check_zu8.cpp) uses units with ceiling 6256, charging 56j. It uses the following necessary conditions.

* The triangle inequalities on half-ranks apply to every line of three masks summing to zero, also with q added to two terms. The symplectic trace is linear and equals i modulo two at i+k=4 and zero at 14 or 41. A shear adding w₁ to w₂ allows the code of M to be no larger than that of M+R. By adding z to either w bit, choose the smallest of the last four codes for H. These changes preserve the quadratic term zw₁ up to linear corrections.
* Use j≥Σm(i)/8 by multiplicity, and the [scalar](const1088.md) and [two-component](plane1088.md) bounds on all projections. At each step the estimate 56j+7(m(k₁)+m(i₂)+m(k₃)) suffices for an early discard. Partial sums of m may be used here.
* For a line containing a rank-two form D, we also compute the [two-column bound](many960.md). Let G be another form of the line. On a fixed third-bit slice, if the D label has weight 64, its support is a six-flat. The errors of B on the simultaneous zeros of the two labels cost at least the number given by the column test. Namely take the two defining covectors of D and map them by the complementary dual of C∧G, equivalent to G+tr(G)q under symplectic interchange. If the two images span dimension zero, one, two respectively, use 0,2,3. In dimension two raise 3 to 4 if the alternating pairing of the covectors under this matrix vanishes. In fact the three counts outside the six-flat are then all even by the vanishing of the first moments and the specified mixed moment. If the D weight exceeds 64 the excess alone gives at least sixteen additional j units. When r equals the polar dimension of M,R, the chosen H is affine. Apply the very same column test to the errors e defined below on P=R=0 whenever any of P,R,P+R has weight 64, since A+qH retains top C.
* To compute the weakest applicable column bound for given codes the routine ginit uses the [simultaneous normal form](twisted8.md) of q,G in four plus four coordinates. It tries all companion blocks of total degree four and all 10795 planes of two covectors (each plane is represented by the two smallest nonzero masks). The involution rev swaps the two coordinate halves. Missing triples are impossible. The same test of possibility applies after adding q to two forms.

Let a,b,c be the weights of P,R,P+R, chosen from the quadratic weights, allowing 128 except at full rank. Set h=(a+b+c)/2. The counts at labels 00,10,01,11 of P,R are s=256−h, u=h−b, h−a, h−c respectively. Require these to be nonnegative. Let e count the ones of A+qH on the first group. The inactive price is 14h+28e. Use e≥12 at s=192 by the three hyperplanes avoiding a six-flat, and e≥8 for an affine zero-set hyperplane. These follow since C+q∧H has no linear factor. At s=256 use the [twisted quartic bounds](twisted8.md).

The active groups have labels shifted by 10. For size u use the charge (16u−128√u)₊, and for the last two groups of size d use (18d−256√d)₊. If M or M+R is affine, on the u group q agrees with an affine function, so the two signed indicator transforms in the [frequency argument](manybal8.md) are identical in magnitude up to frequency shift. At magnitude t the two contributions after correlation loss are at most

    t/2 + (t/2−8)₊ ≤ 8/3 + 3t²/128.

The improved charge is thus at least 18u−2048/3−6u.

For the first group use the [two signed sums](constbal8.md). Let b' be the sum of the normalized Fourier absolute sums of its indicator signed by H and H+q. The charge there, including the errors, is at least

    28e + max(0,18s−256√s,18s−128b'−36e).

Thus use the maximum of the first two alternatives with the e floor and (7/9)(18s−128b') by mixing the first and last alternatives. The additional estimate 18s−128b'−8s follows from e≤s. Each sum in b' is at most √s, and at most a quarter of the sum of 2 raised to the four half-ranks for the signing exponent plus 0,P,R,P+R. Square roots in these upper bounds are rounded up after scaling.

When M,R are independent in polar and r=2, the routine lp improves these last estimates with fixed integer inequalities. For either signing take v₀,…,v₃ to be the four **unnormalized** quadratic Walsh coefficients at an individual frequency. The target for that sum's contribution to 128b' is Σ|Σvᵢ|/8 over the 256 frequencies. For each price row, price the ten quantities vᵢvⱼ/256 (squares first, then pairs in lexicographic order). Enumerate the possible signed powers of two and permitted zeros to bound 64|Σvᵢ| minus this price by its maximum. Across all frequencies each square quantity sums to 256, each pair quantity to 256 minus twice the weight at the xor of their masks. Adding back these totals and dividing by 512 proves the estimate. The prices were found by linear programming, but the check uses integer arithmetic alone.

## Paired parity

On active cells the w₁w₂ coefficient of π is

    (1+P)R + U(x,1+q)

for a quadratic or lower U on x,z, by [the paired-coefficient argument](const960.md). Each occurrence costs twelve in addition to the frequency bounds. Its quartic top is the exterior product of the polars of P,R. We record why the following weight estimates apply, referring to their half-ranks and that of their sum.

* For three positive half-ranks with maximum at least three use 24, except at 1,3,3 where we use 16. At maximum four and minimum at least two use 30. Indeed multiplication by a form of rank at least six on two-forms has kernel just its own span. This follows by testing coefficients in paired coordinates, including any radical coordinates. Thus the product is nonzero. For rank eight, restriction to a hyperplane leaves rank six, so a linear factor would imply that one of the other forms has rank at most two. When such a rank-two form does occur, after using its two defining coordinates the residual two-form on the remaining six variables has rank at least four, excluding a decomposable product. In the rank-six case a decomposable product would require the other form to be supported in the same six-space, since contracting in an outside coordinate would otherwise give the rank-six form times a nonzero covector, which is not decomposable. Inside six dimensions its complementary dual, up to symplectic interchange, is the other form plus its trace times the rank-six form. Rank two requires the other form or its sum with the rank-six form to have rank two. The rank-two summand must be isotropic since a symplectic summand would give trace one and dual rank four. This gives exactly 1,3,3. The claims follow from the [Reed–Muller weight gap](../spectral/zero.md) for nondecomposable tops and the linear-factor criterion for weight below 30.
* If M,M+R both have code 22 and R has rank two, use 16. Indeed q splits into the complementary rank-four blocks M,P. The factor plane of R projects into each block in dimension at most one since adding R to either block does not raise rank to six. Thus R is a cross product and P∧R is nonzero.

## Finishing the independent inactive polar case

The check prints the three dimensions r, span of M,R, span of P,R (all in polar), followed by price, j floor, a,b,c,s,u and the seven codes. It summarizes groups of rows by their largest allowed 56j. For dimension three it appends the sorted string of seven half-ranks.

With r=3 and at least four rank-two forms the following are the only printed summaries.

| Half-ranks | Lists | Required |
|---|---:|---|
|1111111|6| j<67 |
|1111112|25| j<70 |
|1111122|64| j<70 |
|1111222|34| j<70 |

Six rank-two forms with just one rank-four form are impossible, since a four-coordinate Pfaffian would be a quadratic taking the value one just once. In the last two rows every rank-two L projection has weight 64, since a larger weight adds at least eight to the respective starting floors 64 and 68.

Five masks among the seven contain a line. The three minimum projections of that line share a common affine factor, since their six-flat supports meet in 32 points. On the opposite hyperplane all three vanish. A fourth mask independent of the line, another rank-two projection, has polar not containing this common factor, for otherwise all seven forms would share it. Thus its restriction remains of rank two and minimum weight. On the three six-flats avoiding that support inside the hyperplane, B has at least four ones each since the restricted q has rank at least four. Each error is counted twice, adding six to j. This excludes 1111122. For 1111222 the same argument works if a line occurs. Otherwise the four masks form a coset of a plane. Their forms are supported on just four covectors since each pair sums to rank four and the opposite pair has the same sum. All labels are then supported on these four coordinates by the minimum weights. Their union would have size divisible by 16, whereas 2·68=136 is required by the scalar floors and j<70.

For 1111111 at most one scalar weight exceeds 64, since the starting floor is 56. If there is one, use a line and a fourth independent choice among the other six. On the hyperplane avoiding the line this extra minimum label either vanishes or has a six-flat of zeros, giving at least four B errors in addition to 56+8. If all are minimum, the seven factor planes have a common line or lie in three coordinates by the [intersecting plane argument](v.md). The latter gives a union divisible by 32 instead of 112. In the former case the common affine levels agree by the pairwise intersections. The opposite hyperplane adds at least sixteen B errors by two rank-six sections.

The three further r=3 lists and the single list of dimensions 222 all have M of code 22, R of code 14 and M+R of code 32. Write q as the sum of the two disjoint rank-four blocks M and P. In all four rows a nonzero P∧R would add 16·12 by the paired parity estimate, more than the margin. Thus the factor plane of R lies wholly in the P block, as follows by separating terms of different block degrees and using injectivity of multiplication by P on one-forms of its block.

In the three r=3 rows H and H+R have rank two, so both share a line with R. But one of these two, say G, has M+G of code 23. Its projection into the P block has dimension one since it contains the shared line and adding it to M has rank four. Thus G is a cross product of one covector of each block, making P+G of rank four instead of six.

In the 222 row H is affine, and P,R have minimum weights 96,64, so both functions depend only on the P block. The first group has eight of its sixteen points times the entire other block. The eight-point set is obtained from the ten zeros of P by removing two points. Its Fourier coefficients aside from the DC value eight are therefore 0,±2,±4. Exactly eight have magnitude two, at the characters separating the removed points. Parseval leaves two of magnitude four. The mean absolute transform is two. In the second signing q agrees with the other rank-four block on the set, so b'=2+4·2=10. Thus the price is at least 56·68+14·128+(7/9)(18·128−128·10)>6256.

## The remaining affine second label

At r≥2 the check leaves only dimensions 211. Thus R is affine, M has positive rank and H has independent polar. If R is nonzero all 57 rows require R nonconstant, j<80 and a margin below 252. Write L₁,L₂ for the first two J labels. Necessarily L₂=0, since a nonconstant affine component costs 64 on its one half, and on its zero half a nonzero label costs at least 16 or B itself has at least sixteen ones. A constant one costs 128.

The active paired parity word above is now cubic or lower, so it must vanish since 32·12 exceeds the margin. Write U(x,z)=U₀(x)+zE(x) with E affine. The degree-three part of the identity is

    q∧(E+R) = M∧R

using leading forms. Wedging with R shows the slope of E is zero or that of R. In the first case P∧R=0 in degrees two and one, so P has rank two. The single printed row of this kind has a=c=64 and b=128, with H of code 14 and price 6190. The two minimum supports of P,P+R are disjoint, so their common zero set is R=0. There A+qH has top the divided square of q+H, nonsingular before restriction. On this hyperplane e≥16 by two rank-six sections. Even ignoring the entire active charge the price is 56·72+14·128+28·16>6256.

Otherwise M has rank two and j<68 by the check. Then L₁ has weight 64. Indeed a weight at least 128 would force j≥72 unless the two other projections had minimum weight 64. In that case the supports of these two share a defining direction at opposite levels, since their sum has rank two and weight 128. Their common zeros contain two disjoint six-flats giving at least eight further B errors.

Let Y₀,Y₁ be the paired coefficients from Z divided by eight at z=0,1. Their difference has the slope of E by order-four divisibility for X+Z. Thus the sum of their weights on L₁=0 is at least 128−64=64. At fixed z let j_z be the cost in j units on this slice, with constant term B_z. Replacing B_z by B_z+Y_z still gives at least 56 by the rank-two scalar floor. Hence the number of Y_z ones where J vanishes identically in the two w variables is at least

    (wt(Y_z on L₁=0)+56−j_z)/2.

The sum is at least 32+56−j. Each costs twelve. Together with the 56 per unit of j above its floor, this exceeds the margin: the rows have j floor at most 67, giving at least 12·21=252. Thus R vanishes in all remaining cases.

## Scalar continuation when R is identically zero

We now finish the remaining 71 rows of polar dimension two. Write H' = H+M. As before P=q+M. The two inactive w labels are P,0 and the active ones are 1+P,0. Set E=A+qH and let e count its ones on P=0. Both e and the weight of E on P=1 are even by degree. In this section a=wt(P) and s=256−a.

### Linear parity charges

Use the [coupled parity argument](gram8.md), separately at each fixed w₂. Write the difference of X in w₁, modulo sixteen, as

    4(z+M)+8(L'+zQ).

Here the addition inside 4(z+M) is ordinary addition of bits. The quartic top of L' is Γ(M), the divided square of the polar, by lifting M as an integer modulo four. The degree of Q is at most two. These statements also follow by noting that after division by eight the X difference can contribute only degree at most three, and degree at most two on terms also containing z. Define

    V=L'+MQ+M,       O=1+M+H+Q.

On P=1 the active w₁ coefficient of π is V. On P=0 the active coefficient is V+E+O, and at the inactive points where E=0 the corresponding coefficient of X/8 is V. These formulas follow by substituting z=M or 1+M before expanding the signed term.

Let y=wt(V on P=1), w=wt(V+E+O on P=0), v=wt(V), ω=wt(O on P=0). The number of chargeable parity points on the slice is at least

    max(y+w, d, v−e, ω+y−e, (v+ω+y−e)/2),

where d is the six-form weight bound for P∧(C+q∧H). In fact the active sum y+w is the weight of V+(1+P)(E+O), with that top. The other estimates follow by adding to y, on P=0, the contributions V(1+E) and V+E+O as bits. For the last inequality twice their sum plus E is at least V+O in ordinary integers. The same bound d holds for e by multiplying E by 1+P. Use twice the lower bound on one slice, giving 24 times this maximum. At a=64 use e≥12 as before.

* If the polar of O is neither zero nor P then ω=(wt(O)+wt(O+P)−a)/2. At half-rank k of P equal to 1,2,3,4, the first two weights together are at least 128,128,160,176 respectively by rank subadditivity.
* Otherwise the top of V is one of Γ(M)+M∧H and Γ(M)+M∧H+M∧P. Bound v by the smaller of their four-form bounds in [the Gram calculation](gram8.md), and y by the six-form bound for P times either top. The top controlling w is P∧Γ(P), by expanding divided squares. Use 0,0,4,10 for w according as k=1,2,3,4.

In both cases use v≥16 if M has rank six and v≥30 if it has rank eight, since its top Γ(M)+M∧Q multiplied by M gives the divided cube of M, nonzero and in rank eight without linear factor. The six-form weight bound used above is zero for zero top and otherwise the rank of its complementary alternating matrix plus two.

The [Gram verifier](check_zu_gram.cpp) computes simultaneous lower bounds, retaining the separate minima. For a code of M equal to 13,14,31 or 41, use the simultaneous normal form of q,H from the first check and try M a rank-two form or its sum with q. For M of code 23 or 24 and H of code 14 do this with the roles interchanged. For M of code 22 take the split into two four-spaces. Try the 64 possible internal alternating forms in each block, and all cross-term matrices up to the two blocks' symplectic transvections, as in [the common method](gram8.md). For unenumerated cases we use zero for the computed bounds, except for the following elementary improvement.

If M,H,H' have codes 23,24,24 respectively, use d≥4. Indeed P∧(C+q∧H) multiplied by M gives the volume form when M has trace one. If its trace is zero, the four-dimensional covector image of M is symplectic. To see this, if the inverse symplectic pairing restricted to that image had rank zero or two, adding M to q could lower rank only for trace one. In coordinates on the covector image the kernel test for q+M reduces to the matrix I+DM, with D the restricted inverse pairing. For rank two put D on the first pair and the determinant is (1+tr M)². Now split q=q₁+q₂ on two four-spaces with M in the first. The component of the six-form of bidegree (2,4) is the second volume times q₁+M plus a possible multiple of that volume times M. It is nonzero since q₁+M has rank two.

### The two spectral bounds

The signed indicator on P=1 has exponent A+(1+q)H, so its transform is divisible by four. Indeed the support has size divisible by four and the signed exponent with any linear modulation has even weight there by degree at most six after multiplication by P. Thus replace √a in the zero-label bound by (a+t(t+4))/(2t+4) for consecutive multiples t,t+4 bracketing √a.

On P=0 the two approximate signs from the first comparison give pairs of quadratic signs with half-ranks (i_H,k_H') and (i_H',k_H). For either pair h,g the two Fourier supports have sizes 2^(2h),2^(2g). Their signed overlap is c'=(1−a/128)·2^(h+g) by Parseval. Their unsigned overlap o is at least |c'| and, if nonempty, at least 2^max(0,2(h+g−4)) by affine intersection. Nonemptiness holds if either half-rank is four or c' is nonzero. The corresponding part of b' is therefore bounded by

    min(√s, (2^h+2^g)/2 − (o−c')/2^(1+max(h,g))).

Use the lower bound for o here. For every possible even e, retain the original error-sensitive bound 28e+max(0,18s−256√s,18s−128b'−36e).

### Refinements of j on a few small configurations

The table gives additional floors by ordered codes. We justify them below. A nonzero affine L₂ would force j≥80 as before. Otherwise j is half the union size of the two L labels plus the B errors on their common zeros. The two label weights and that of their sum, added and divided by four, give this first term.

| M | H | H' | j floor |
|---|---|---|---:|
|13|14|24|71|
|23|14|14|71|
|13|24|24|68|
|23|14|24|69|
|24|14|24|65|
|22|24|24|79 or 76 as below|

We can assume all three scalar weights minimal. In the last four rows any increase costs at least eight. In the first two rows any increase on a rank-two projection costs at least sixteen, and minimum rank-two projections on disjoint factor planes already give a minimum rank-four sum. Thus the labels are functions of coordinates on their joint covector image W. Let D be the restriction to W of the inverse symplectic pairing for q, and write y for the coordinates in W and z' for the remaining coordinates. We discuss B on the complete z' fibers of those y where both labels vanish. The radical of q on the fiber direction has dimension dim W−rank D by symplectic identification.

**First two rows.** The two rank-two projections have disjoint factor planes, so dim W=4. Also D has rank four by the rank-zero or rank-two determinant test above. In the first row the trace of the rank-four sum is one and its complementary rank is eight. In the second the trace is zero and the complementary rank six. In the split into symplectic blocks, q on W has nonsingular cross pairing between the two factor planes. Indeed at least one is isotropic for D, forcing the off-diagonal block of D and also that of its inverse to be nonsingular.

The zero fibers form a three by three array, since on each factor plane the projection excludes one point. Every four-bit row in z' has odd weight by its volume coefficient. All singleton rows have the same singleton location since their pure cubic coefficients are fixed. If none is a singleton the claim is immediate. Otherwise subtract this singleton word from every row and record the resulting quadratic polar in z'. On a rectangle of two rows and two columns of the array, the sum of the four records is the z' polar of q multiplied by the pairing between the two differences. This follows from the quartic top C, as terms of lower degree contribute only affine variation of the quadratic polar.

At least two entries are nonzero, since any two row indices admit some pair of columns with pairing one. If precisely two entries are nonzero each can be isolated by some rectangle, so each has rank four. A nonzero entry costs at least two extra B errors over a singleton, and rank four costs at least four by the minimum weight six for a rank-four quadratic. Thus at least 9+6 errors occur and j≥56+15.

**Next three rows.** The image of the rank-two label intersects that of a rank-four label since their sum has rank four. Thus dim W is four or five. The three minimum weights in each of these rows give 128 common zeros, so the starting j is 64. Any nonconstant affine function in y has at least 32 ones on these zeros. Indeed average its four weights after adding all label combinations, then subtract half the union size. Equality requires that all three translated nonconstant labels also have minimum weight, so the slope lies in all three images.

If rank D≤2, the two rank-four labels have complementary rank below eight exactly when their trace is one, by the same determinant test. This is impossible for the third and fourth rows by additivity of trace. At rank D=4 and dim W=4 each of the eight zero fibers costs at least one by the four-bit volume. At rank D=4 and dim W=5 the residual three-space has polar rank two. The cubic coefficient in z' varies with y by the nonzero radical covector in W, by expanding C on that pair and the cross pair. Thus at least 32/8=4 of the fibers have odd weight. In row four equality is impossible. It would put this radical covector in both factor images. Writing it as a, we could write the forms as ab and ac+de. Then adding ab to the latter cannot change its complementary rank. In fact in q the partner of a is independent of all the displayed covectors and can be shifted by b. This contradicts codes 23 and 24.

In row five we need just one error when rank D≤2. At dimension four and rank two the residual rank is two and a cubic coefficient again varies by a nonzero radical covector, which suffices. In all remaining cases the fiber direction is totally isotropic. Now the quadratic coefficients on the fiber have top parts all pairwise products of independent radical coordinates on y, since each radical direction pairs outside the fiber. For dim W=4 there are four such coordinates. If B vanished on all zero fibers, every pairwise product would be affine on the eight y in question. The space of restricted affine functions would be an algebra containing all point indicators, impossible in dimension at most five.

For dim W=5 the three products are independent modulo affine functions on the full five-space, whereas the space of quadratics or lower vanishing on the zero fibers' y has dimension two. Indeed take the two minimum labels in affine coordinates as (a+α)(b+β) and ac+de. The minimum weight of their sum forces α=0 by counting on a=0 and a=1. Absorb β in b. Any quadratic vanishing on the common zeros, on a=0, is a multiple of de since it vanishes when de=0. Subtract a multiple of ac+de and the remainder is a times an affine form. At a=1 this form vanishes for b=0,c=de, so it is a multiple of b on that hyperplane. The assertion follows.

**Last row.** Here M lies on the first four-space of a symplectic splitting. The Gram verifier finds dim W equal to four, five or six and keeps these possibilities separate. At dimension four the seven zero fibers give seven B errors. At dimension five D has rank four since W contains the first block, and the affine count above again gives at least four odd fibers. Thus use j≥79 or 76 respectively, starting from 72.

At dimension six W adds a two-plane in the complementary block. Denote its two-form by D'. The verifier checks that H+D' and H'+D' have rank six. On a zero fiber of dimension two, the quadratic coefficient of B has polar in y equal to M+D' if the added plane is symplectic and D' if it is isotropic. This follows by expanding C in the two splittings: the other block has either an internal pair on each side or two cross pairs. Adding the four label combinations gives half-ranks 1,3,3,3 in some order. Thus the signed sum of the coefficient on the 28 zero fibers is at most (32+8+8+8)/4=14 by quadratic bias. At least seven fibers cost an error, again giving j≥79.

### Reproduction

Run with assertions enabled.

    g++ -std=c++17 -O3 check_zu8.cpp -o zu8
    g++ -std=c++17 -O3 check_zu_gram.cpp -o zugram
    ./zu8 > zu8.rows
    python3 check_zu8.py zu8.rows ./zugram

The [final check](check_zu8.py) reads the 71 scalar rows, requests the corresponding polar bounds from the Gram verifier, and makes 73 comparisons after separating the three dimensions in the last row above. It rounds square roots up to millionths and otherwise uses rational arithmetic. The least excess over 6256 is 48/5. This excludes R=0 and completes the exclusion for r≥2.
