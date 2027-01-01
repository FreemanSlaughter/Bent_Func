# Two coincident linear matrix planes with a common factor in weight 1152

Use the six index bits x with T of rank six and 36 active indices. Suppose the internal restrictions of J,F have degree at most two and both matrix images equal the same two-dimensional linear space of rank-two forms and zero. We exclude this case. Any two independent rank-two forms whose sum has rank two have intersecting polar images. Thus, in suitable internal coordinates y,v₁,v₂,u₁,u₂, the paired terms in F and J are

    y(a·v),       y(b·v),       b=a+constant,

where a is a pair of independent affine forms in x. We call each individual x a cell, and the sixteen indices at fixed a a class. Use [the weight and frequency bounds](ellconst6.md), multiplying weight units by 28. Thus the ceiling after charging the origin is **722**. The [common factor estimate](star6.md) charges J at least 16·28. Its elementary baseline is 12·28 from 48 cells of rank two. In F each inactive cell with a≠0 costs at least seven. There are at least eighteen of these.

## Parity and labels

The quartic coefficients on the internal variables of X/8 modulo two are independent of x. They agree with those for Z/8. A nonzero quartic would force at least two points of P in each active cell since the paired term of F has rank at most two. Likewise there would be at least two R points in every zero J cell. Write j for the J weight divided by 32. The zero class of the J matrix has at least 16−2(j−12) zero cells. The total charge would be at least

    28j+18·7+36·7/2+3(16−2(j−12)) ≥ 724.

So these quartic coefficients vanish. In particular P is cubic or lower on active cells. For a≠0 let D be the combination a₂M₁+a₁M₂ of the linear coefficients of v in F, and G the two linear coefficients of u. Put Rₐ=(D,G). Its vanishing means that internal Fourier label zero occurs with magnitude 1/2 in the sign of F. A nonzero Rₐ raises the inactive weight to half, an extra seven. A zero Rₐ on an active cell permits a charge of seven from frequency zero.

Project the cubic coefficients of P to the five triples yv₁v₂ and yvᵢuⱼ. The projection is

    K(x) + (a₁a₂,0,0,0,0) + (D,a₁G,a₂G),                         (1)

where K is affine. The integer coefficients of X in the internal triples are multiples of eight since the restrictions of F are quadratic. After division by eight their residues are affine by the next order of divisibility. The lift of the sign contributes the products of two distinct monomials with union that triple. In particular the product of yv₁ and yv₂ contributes a₁a₂. Write Eₐ for the first two summands of (1), and Hₐ(Rₐ) for the last. A mismatch Eₐ≠Hₐ(Rₐ) charges at least seven on that active cell, reduced to six when already using a frequency bound there.

Thus for a≠0 use the additional charge, in counts on that class,

    7i+7z+7p−c,                                                   (2)

where i counts nonzero Rₐ on inactive cells, z counts zero Rₐ on active cells, p counts active mismatches and c counts the overlap of these last two events. On a=0 use all five linear coefficients as the label. Nonzero labels on inactive cells cost fourteen. On active cells at a fixed label use sixteen per cell at zero, and at a nonzero label with multiplicity n use the integer part of max(0,18n−32β(n)). Add six for each mismatch on the active set, i.e. E₀≠0. All zero-frequency charges use the single aggregate estimate, valid also for differing peak magnitudes since the subtraction per frequency and the second-moment bound are unchanged.

In J add seven per nonzero radical label on b≠0 and fourteen per nonzero full label on b=0, using the corresponding definition with L in place of M, always retaining the overall floor 16·28.

## Four coordinates on a class

Write ν for four free coordinates on the classes. On the common direction T has rank four or two. In rank four choose paired coordinates orthogonal to two complementary index coordinates. By translating ν one obtains the sum of two products there, and the remaining two-bit quadratic is one at three of its four points by the global sign sum. Its unique zero can be placed at class zero or class one by a change of the two class coordinates. In rank two take the nondegenerate pair in the common direction and two radical coordinates. The latter pair nondegenerately with the quotient coordinates. Thus the four restrictions are, in the notation of the check with s=0 or 1,

    ν₁ν₂+ν₃ν₄+[a≠s],            or
    1+ν₁ν₂+(a+s)·(ν₃,ν₄).

In the second form the unique class constant on the radical has twelve active points, fixing the constant there. All other class constants may be set to one by shifting the radical coordinates affinely in the class parameters. Indeed on the three nonzero values of a+s the two linear and one quadratic monomials span the three functions of the required adjustments. The class names 0,1,2,3 use the low bit first. The four types in the program are the first form at s=0,1 followed by the second at s=0,1.

Each internal linear coefficient is quadratic or lower in the six index coordinates. Its polar part in ν is common to all classes and both functions. Let U be the space spanned by the two polars for u. Normalize them to a basis, padded by zero if needed. Write i,j for the polars for v₂,v₁, and k for that of y. Take i,j separately modulo U by adding linear combinations of v to u. Take k modulo U,i,j by adding multiples of y to u,v. These substitutions only introduce affine changes in the linear coefficients from the paired terms. The polars of D in the three nonzero classes are i,j,i+j. The six bits encoding a polar stand for the pairs 12,13,14,23,24,34. All cost comparisons are necessary conditions and may relax arbitrary affine additions on each class.

## Finite comparison

[check_star2ell.cpp](check_star2ell.cpp) uses integer counts. The steps below describe the reductions and the meaning of its five comparison counts.

1. Enumerate the spaces U and normalized triples i,j,k. For three or five labels with prescribed polar span, change label basis to a basis of that span padded by zero. Intersect zero sets of its components over all 32 affine additions to each, retaining distinct masks. Use these for the minimum J counts and minimum inactive and active F label charges, plus six times the separately minimized mismatch count on each nonzero class. For that count any matching requires Rₐ to equal a specified affine map, so use the smallest active weight of a vector with the prescribed polars. At b=0 with rank-four restriction of T, at least 28 is due since the fixed-internal-bit J sections have nonzero quartic on this class.

   At a=0 one may also charge for groups forced to have equal labels. Prescribe the inactive points at label zero. Test all components with the allowed polars and affine additions vanishing there. If two points cannot be distinguished by any such component their labels coincide. The code uses this both inside the mask calculation and, in C0, over every subset of inactive points proposed as the exact zero set. The latter allows all polars in the span, also detecting forced zero labels. Equal-label groups need not have distinct labels from one another, since the character estimate can be applied separately to disjoint groups.

   If the last four coordinates of K have constant restriction in ν, on any nonzero class either these coordinates are zero, in which case every inactive D=1 or active D=0 costs at least seven, or an active success must have a specified component of G equal to one. If the four coordinates are outside the image of Hₐ, every active position fails. So one may always charge seven times the least distance to T among scalar functions with polars in U or the polar of D. If those four coordinates vary in ν, at least two nonzero classes have nonzero variation modulo the respective images of Hₐ since the three two-dimensional external images intersect pairwise trivially. On each such class and class zero force at least the minimum number of active points in a half of the class as mismatches. These tests leave only U of dimension at most one.
2. Enumerate the 20 bits of the common ν-linear part of K. On class zero the mismatch minimum is the number of active points outside a largest fiber of that linear map. For a nonzero class, split the five outputs into three on the image of Hₐ and two complementary outputs. In the program the first three keep the scalar and the first available pair, with the other two equal to the remaining pair or the sum of the two pairs. In the ν dual let V be the span of the two complementary rows of the slope. Enumerate the three slope rows of Rₐ modulo V. For a choice of quotient slopes minimize 7(i+z) and 7i+6z separately over the actual slopes and constants. The minimum p is obtained from the largest fiber of the five-component mismatch map without constants. Its fiber sizes depend only on the quotient slopes, because adding a complementary row to any of the first three leaves equality of outputs unchanged. Use the greater of the two minima augmented respectively by 6p and 7p. The routine calc tabulates this calculation for each V, with least coset representatives, which form a linear complement. Every surviving K has zero ν-linear part.
3. Enumerate the constant values of Eₐ on the three nonzero classes. They determine E₀ since all four sum to the first unit vector by (1). Minimize (2) over all three affine corrections independently per nonzero class. Retain the J and zero-class bounds above.
4. In classF record the minimum (2) for each pair of slopes of G. Enumerate the three such pairs, giving the fourth by summation since these slopes are affine in a. This gives the corresponding J slopes up to addition of a common pair of rows, even after the classes are reindexed by b=a+constant. Minimize over those 256 additions, allowing independent constants and other affine label components on each class. For the F zero class the routine CF now enumerates all affine additions for v,y and all constants for G at its prescribed slopes, using the actual active label multiplicities. The survivors all have U=0 and zero slopes of G on the classes.
5. Finally retain the two constant G bits on each of the four classes and repeat the same F price comparison.

The numbers retained at successive stages are as follows. Stage 4 counts the triples of slope pairs with their earlier parameters. Stage 5 counts the additions of the four constants for G. The last two columns partition stage 5.

| Type | 1 | 2 | 3 | 4 | 5 | G=0 | G nonzero |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 44 | 44 | 33 | 33 | 33 | 33 | 0 |
| 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2 | 104 | 56 | 33 | 30 | 30 | 30 | 0 |
| 3 | 150 | 116 | 232 | 144 | 144 | 84 | 60 |

## The last comparisons

If G=0 then φ=T(−1)^F uses at most three internal coordinates. The check bounds j+f≥21 from just the J price and inactive F baseline. Write e for the sum of the squared internal means of the active signs. The disjoint-support argument of [radical6.md](radical6.md) yields

    (7/4)(j+f)+1/8 ≤ 19/4+e/8+2√(7(36−e)) ≤ 19/4+2√252.

Indeed the internal zero frequency contributes the bound 8+e/8 for the two correlations together, and the other seven use Cauchy. This is impossible.

In each of the sixty remaining rows, the price is at least 708. The last four coordinates of K form an affine map with linear rank one in the class parameters, as checked by taking the two differences of three values. In J the minimum price above its baseline is 112 or 140. The three nonzero b classes have required radical label counts at least 0,4,4 respectively from the polars i=0,j=1,i+j=1. These three charges plus the separately calculated minimum on b=0 already attain that 112 or 140, as checked in finish. For that separate minimum it suffices to set the external label to zero, since an additional nonzero component cannot decrease the union count. Every cell of rank two that fails to attain its minimum 1/4 costs at least seven extra unless already counted. With only fourteen left, each nonzero class has at least ten cells attaining its minimum.

The corresponding four cubic coefficients of Z/8 differ from the last four of K by a constant since X+Z is a half Walsh spectrum. As functions of b they therefore also have linear rank one. We first determine the value of this affine map at b=0.

On b=0 the linear coefficient vector of J has minimum nonzero count four or six respectively, since its charged amount is 112−56 or 140−56 in units of fourteen. With fourteen left at most one additional cell there can be nonzero. Thus at least nine cells have J identically zero. A nonzero four-vector for Z/8 on that class forces R nonzero of degree at most three there. This costs six per cell, impossible. Consequently the four-vector vanishes at b=0. A linear rank-one map now takes the same nonzero value on two distinct nonzero b classes. On at least one it lies outside b⊗c.

On each minimum J cell in that class, J is the product (y+d)(b·v+e) with bits d,e. Restrict to b·v+e=0, leaving y, the remaining v bit, and both u bits. The high cubic coefficients of R are those of Z/8 restricted there since the subtracted sign is constant on the cell. In particular a coefficient involving y, the remaining v bit and one u bit is nonzero by the preceding failure of membership in b⊗c. There are no quartic terms. Hence at least two points of the cell outside J have R=1, costing three additional units per cell. Even ten cells exceed the remaining fourteen. This proves the exclusion.
