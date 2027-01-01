# Two varying left coordinates, both images containing zero

Use the hypotheses and notation of [the right-factor argument](right6.md). We treat the remaining pair of type 0AAA with common right factor. Both mixed parts are

    (a₁v₁+a₂v₂)u₁,

where a consists of two independent affine coordinates of x and differs between J and F by constants only. The labels are H=(b,c), L=(L₁,L₂,L₃). All five labels have matching quadratic parts in the two maps. The six-variable constant term B in each has the full quartic top. The four classes of each map are indexed by a=00,10,01,11, in this order, using the map's own a. A class has sixteen x positions.

Scale the budget by 56, so the ceiling is 1444. The J baseline is 14·56 and the triple bound gives at least 17·56. Indeed in the triple labels L₁+a₁u₁, L₂+a₂u₁ two independent polar parts involve a spare coordinate. For F write z for the number of inactive points of the zero class. Its baseline is 28·14−7z, with z at most 10. Thus at most 170 units remain beyond 17·56 and this F baseline.

## The second component

We first show c vanishes on both sides. A nonzero c in J costs at least 14 above baseline at every occurrence, hence a nonzero affine c or one of rank at least four is impossible. The rank-four case gives 20·56 and the F baseline is at least 322. Since c in F then has rank four as well, it has at least four inactive ones by the [scalar count](ellconst6.md), adding at least 56. If the rank is two, both c have rank two. This already gives at least 18·56 for J, leaving at most 114. Write n,q for the inactive and active counts where c in F is one. The inactive charge is at least 14n. Also each active departure of c from a fixed target costs 6 by the parity comparison in [simple.md](simple.md), applicable since the mixed terms all use u₁ and their products with δ(v) vanish. Thus the added price is at least

    14n + 6 min(q,36−q).

We have n+q≥16 and q−n≤12 by the Walsh bias of c+T, whose rank is at least four. These inequalities alone give n≥2. In fact n≥4 because a rank-two positive-bias support is a four-flat, on which T has rank at least two, and other rank-two supports already have at least 32 points. For n≥9 the charge suffices. Otherwise q≤20 and min(q,36−q)≥16−n, giving at least 128. This excludes rank two. Now c in F is affine, and if nonconstant it has n≥12 and q=16 or 20, again impossible. The constant one fails as well.

The target for H on the active side must be (1,0). Otherwise each active point costs at least 5 by the zero-frequency estimate when b=0 and at least 6 by the parity test when b=1. This would give 180. Consequently at b=0 on the active side one can charge both, giving 11.

## Local prices

Put M=[L≠0] on the zero class, and on any other class put

    D=a₁L₂+a₂L₁,    M=[D≠0 or L₃≠0].

The following entries are additions to the baselines. Use the inactive column on all J positions.

| Class | Condition | Inactive | Active |
|---|---|---:|---:|
| zero | b=1 | 21 | 0 |
| zero | b=0 | 14M | 11+18(1−M) |
| nonzero | b=0 | 7 | 11 |
| nonzero | b=1 | 14M | 14(1−M) |

The zero-class improvement uses sign magnitude 3/4 at zero when L=b=0. The nonzero-class improvement uses magnitude 1/2 at zero when b=1 and L is in the span of a. All zero-frequency prices use a single aggregate estimate. The inactive entries follow by summing first over u. No price for a wrong choice of B is included.

## Four-bit comparison

The [check](check_rightboth6.cpp) uses four residual coordinates r within each class. Their common polar restriction of T has rank four or two. In rank four, remove the residual linear terms by affine shifts depending on a. The four restrictions are p=r₁r₂+r₃r₄ once and 1+p three times, since the total active count is 36. In rank two remove the slopes on the paired coordinates in the same way. The slopes on the remaining two coordinates range bijectively over their four possibilities by nondegeneracy of T on six bits. The class with zero slope has twelve active points by the total. Change the residual basis and shift the last two coordinates by affine functions of a to obtain the four restrictions

    1+r₁r₂,    r₁r₂+r₃,    r₁r₂+r₄,    r₁r₂+r₃+r₄.

Indeed the constant adjustments by the last shifts span all functions of a vanishing at the zero-slope class. Up to linear relabeling of the two class bits, accompanied by the dual change on v₁,v₂, it suffices to choose which of these weights occurs on the F zero class. The check takes its possible weights 6,10,12,8. The residual coordinates on J are the same after allowing the constant shift in a.

Write h,c',d,e for the four residual polar parts of b,L₃,L₂,L₁, respectively. Here c' is unrelated to the eliminated c. These are shared across all classes of both maps. Each has 64 possible values. The polar parts of D in the three nonzero classes are d,e,d+e. The enumeration proceeds as follows.

1. For each polar quadruple minimize each class independently, allowing all 32 affine corrections for each of b,L₃,D. On each zero class use any one scalar projection of L, dropping the active 18 improvement, then maximize this bound over the projections. Use the larger of the J bound and 17·56.
2. Restore the full local table. At fixed affine parts of b,L₃ minimize over the independent affine corrections of D, or of L₁,L₂ on the zero class. In each map separately the four residual slopes of a given label sum to zero, since these slopes are affine in a. The xor of the four constants is its coefficient of a₁a₂, the same in both maps. The check minimizes pairwise at fixed xor and combines these minima for each choice of both constant parities.
3. Also equate between the maps the two slope increments from 00 to 10 and from 00 to 01, for each of b,L₃. These increments are mixed quadratic coefficients and are unchanged by the constant shift in the class coordinates. Enumerate the affine parts in three classes, determining the fourth slopes by xor and allowing both constants freely. For J retain the least price at each key formed by the increments and the two constant parities, then match F at the same key. Branches exceeding the budget even at the opposite side's previous minimum and the unused classes' local minima can be omitted.

| Active in F zero class | After 1 | After 2 | After 3 |
|---:|---:|---:|---:|
| 6 | 160 | 0 | 0 |
| 10 | 0 | 0 | 0 |
| 12 | 99 | 11 | 3 |
| 8 | 75 | 15 | 3 |

The final six rows all have combined lower bound 1432. In each, h=c'=0 and (d,e) is a nonzero pair of multiples of r₁r₂. In each row the check also verifies that step 2 alone gives F a lower bound of 480 independently of J, even minimizing over both constant parities. Thus at most 964 is available for J. The sum of the J local prices alone is at least 168 above its baseline, so the 17·56 floor conceals no extra charges.

## Finishing the six rows

Take the J coordinates so L₁ has residual polar r₁r₂ and L₂ has residual polar zero. This is just a change of basis in the two left coordinates. On the zero class the extra price is at least 56. Indeed b is affine there and a nonzero b costs at least 8·21. With b=0 the nonzero polar of L₁ gives at least four nonzero values of L. On each of the two classes with a₂=1, the price is also at least 56. If b is not identically one, at least eight zeros cost seven each. Otherwise D has a nonzero polar and therefore at least four ones costing fourteen each. These three lower bounds already sum to 168.

There are just twelve units left above the combined comparison. Every local J sum is a multiple of fourteen, since b is affine on each class. Thus the preceding bounds must all be tight, and the remaining class a=10 costs zero extra. On the zero class b=0 and L has support of size four. Since L₂,L₃ are affine, both vanish. The optimal constant there is B=L₁, as δ(v)+L₁v₁ has weight 1/8 or 5/8 according as L₁=0 or 1. On a=10 we have b=1 and L parallel to a, so again the optimal constant is B=L₁. A wrong constant on either class costs at least fourteen extra and is impossible. Thus B+L₁ vanishes on the five-flat a₂=0. Its quartic top on this flat is the divided square of a rank-four form, which is nonzero. This contradiction finishes the case.
