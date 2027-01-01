# Phase tests for the boundary at 688

Use the numbering of the [36 boundary classes](boundary688.md). The [table](b688_checks.txt) reports a cover of quadratic masks per tested model. A zero in the **left** column excludes the entire model. Positive entries count records still needing a test at this stage. Each [remaining record](b688_remaining.txt) gives the model number, mask and separate upper bounds on b and e. The two bounds need not occur together. The [transverse derivative comparison](b619_688.md) and the [short calculation for b26](b26_688.md) treat the ten-coordinate records. The [cubic coefficient comparison](b9_688.md) handles the 25 records of b9.

The comparison for b24 excludes **every residue of the same cubic part at weight 704 or greater**. For b25 it applies at weight 736 and above. A linear system on seventh moments tests equality in the odd support bound. The parity argument for families of intersecting flats below uses only a lower bound on inactive weight outside each flat, and applies to symmetric differences at any weight.

## Phase cover

Write T for the residue, q for the odd phase and B,C for the two corrections in the [degree-nine notation](phase576.md). For X=(1+T)B, put b=wt X, c=wt C, e=3c+4z₁. Denote the even defect by D and by S(k) the sum of the k largest absolute Walsh coefficients of the sign of q. At weight 688 the basic defect is 301. The required zero adds one. Thus

    D even,   D ≥ 302 + 3b/4,   144 ≤ e ≤ floor(S(1024+D/2)/32) − 128 − 4D.

Both weights b,c are even. When the dual Ξ of the third divided power has rank r>0, [the nine-flat argument](../spectral/cubic.md) gives e≥240 and the [Gram argument](upper968.md) gives b≥r+2. The spectral upper bound decreases with D by Parseval and is below 144 by D=1000.

Use q=T plus a quadratic up to affine terms. The [preparation](prepare_b688.py) obtains affine symmetries by signed Walsh comparison. It suffices to use any subgroup. The [generator](gen_t672.cpp) takes coupling subspaces, removes the linear combinations of slopes times linear forms and the quadratic contractions, and enumerates the quotient in two stages as in the [672 calculation](high_t672.md). The flag selects the coordinate covectors whose indices are set in its mask. Project to pairs outside the flag. The projection kernel is checked invariant under the generators used. A list of representatives need only cover all masks, so stabilizer subgroups and repetitions are allowed. The [translation version](gen_tri688.cpp) is used for b7, b8, b22 and b23.

* **b24 and b25.** Each representative splits as δ(x) plus a word in the other eight bits. In the fibre of flag 7 the remaining 24 mixed terms are three rows on those eight bits. Independent basis changes of x preserve the word. The [fibre calculation](splitb688.hpp) visits all 2²⁴ arrays modulo these basis changes, obtaining 1+255+10795+97155 representatives before applying the other stabilizers.
* **b10.** Use flag 1539 with pairs inside the flag ordered last. A [second reduction](fastgen_b688.hpp) retains shears fixing the flag pointwise and acting trivially on its quotient. It checks preservation of the chosen projection and verifies on every basis vector that a shear changes the mixed coordinates of the fibre by a constant. Choose a basis of these constant shifts and clear their pivot bits by the corresponding shears. Other fibre coordinates may change, and the program computes those changes too. Every omitted point is therefore equivalent to a retained point. Applying any stabilizer and clearing the pivots again still relates equivalent points.

## A bound outside symmetric differences

Put h equal to the binary rank of the matrix of dot products of affine and quadratic-or-lower evaluations on the support of X. The Gram matrix for affine evaluations alone has rank r. All entries in these two matrices are moments through degree three, so depend only on degrees eight and nine in X. These agree with those of (1+T)R(T), where R is the second binary digit of the sum of the ANF monomials. See the [lift calculation](b21_672.md) and [rank routine](gram_b672.py).

The affine rows span at least h dimensions. When r=0 and h>0, the constant row gives one more dimension since it is nonzero and orthogonal to all quadratic rows. For a subspace of dimension d whose internal pairing has rank r, the ambient dimension is at least 2d−r. Consequently b is at least

    β = 2h−r if r>0,    2h+2 if r=0<h,    0 otherwise.

On each inactive eight-flat T vanishes and B has degree at most four. Extending its restriction by zero multiplies a quartic by the three equations of the flat, giving degree at most seven. Therefore erasing X on **any symmetric difference** of inactive eight-flats preserves both matrices. At least β points lie outside that difference, regardless of overlaps.

## Screening and support moments

For each [cut](cuts_t672.cpp) use the [individual floors and pair comparison](high640.md) on its eight translates. The directions all lie in the core variables, so multiplicities can be computed on the core. Write yᵢ(E) for the least inactive weight allowed by the individual table at odd charge cap E and let Lᵢ be the pair lower bound on e. A missing table floor is conservatively allowed to be zero in the first pass.

Modes 0 and 1 in the table use the [ordinary screen](screen_boundary680.cpp) at 688. For each spectral allowance test that the floors fit under the b allowance, individually and in sum with maximum incidence as multiplier. Compare the highest admissible cap against all Lᵢ. Models b24 and b25 omit the incidence test to give the bound independent of T below. The column before **pairs** counts records at this intermediate stage.

Modes 2 and 3 use [incremental thresholds](quick_b688.cpp). Let D₀ be the least even D at least 302+3β/4, and Dᵢ(E) the corresponding value with β replaced by β+yᵢ(E). The cap at D₀ must be at least

    min over E ≥ max(Lᵢ, e_min) of E + floor(13(Dᵢ(E)−D₀)/4).

Here e_min is 144 or 240 as above, and E through 1000 suffices by Parseval. Indeed a feasible charge E requires D≥Dᵢ(E). In units of 16 at most 1024 absolute spectral entries reach four. Increasing D by two thus adds at most 3/2 in S/32 before rounding, while losing eight in the cap. This proves the threshold. For a fixed cut, adding any difference of label polars to all eight simply permutes the labels. The cache reduces the common added polar by these differences and tests the whole reduced key. For these modes the column before **pairs** counts cache misses.

In [mode 3](quick_d10_688.cpp) write the phase as q₀(x)+tλ(x) on ten bits and one more bit. Its Walsh coefficients are the sum and difference of the two ten-bit coefficients at u and u+λ. In units of 16 all absolute values have the [same parity](../spectral/cubic.md), so the kth largest vₖ at k=1024+D₀/2 is one of two values, zero and two or one and three. The sum of the k largest values v is the minimum of hk+Σ(v−h)₊ over these two values of h. It is attained at h=vₖ. Both incremental screens compare sampled results to the full histogram calculation.

The [second pass](post_b688.py) computes the [support moment floor](moment688.md) on c. It restores the spectral allowances between the necessary lower and upper charges, with b rounded down to an even number. Every remaining cut floor must be at most b−β. The sum of the floors must be at most the maximum multiplicity times b. Use also the [rank-six improvements](high656hi.md) and the [derivative tests](finish656.md). The stationary and all-volumes tests, when used, act at the largest retained cap. In particular b0 needs an all-volumes test at cap 504 on cut zero.

For p=512 the projection bound (3) of the [moment calculation](moment688.md) is used with the elementary variance floor k(4−k) on a four-point fibre with k negative adjusted signs. Indeed the k(4−k) pairs of opposite signs have distinct residues modulo four, so their squared differences are at least four. Divide by the fibre size. In modes 1 through 3 this bound is folded into the first budget comparison after the moment calculation. For an unused bit and 1024 Walsh magnitudes of 64, the [pair moment](phase576.md) instead gives e≤712−3b and 30b+9e≤5328. Try all even b under these bounds. Mode 0 retains the ordinary allowances and applies the projection last.

## Three planes of labels

Number cuts from zero in the order generated. In each pair of cuts below, the symmetric difference is a central cut P. The portion outside P is a shared seven-flat. The two pieces inside P are complementary seven-flats of P. Each group consists of three pairs. Within a group, every point of the outer pieces is counted exactly twice. Different groups are disjoint outside their centres. All these incidence claims follow from the cut masks and are checked directly. A proper intersection of distinct eight-flats giving half of either is a seven-flat.

For an inactive allowance b put M=b−β. Each cut uses at most M points by the symmetric difference bound. The weight p on P belongs to 0,16,24,28,30 or the even integers from 32 up. Every seven-flat weight belongs to 0,8,12,14 or the even integers from 16 up by the [low-weight classification](cubicfactor.md). For two floors l,r in a pair, take the least seven-flat weight t such that for seven-flat weights a and p−a,

    l ≤ a+t ≤ M,       r ≤ p−a+t ≤ M.

This lower bounds the actual outer weight. Add the three t values of a group and divide by two for a lower bound on its total outer weight. Also record their maximum.

**b6 and b9.** Use P=6 with groups

    (0,10) (1,11) (2,12)
    (3,7)  (4,8)  (5,9)
    (13,14) (15,16) (17,18).

**b19.** Use P=3 with groups

    (0,4) (1,5) (2,6)
    (7,8) (9,10) (11,12).

In each case the sum of the group totals plus p cannot exceed b. Choose one pair attaining the maximum in each group. Take one cut from each chosen pair and form their symmetric difference. Toggling P preserves all the outer pieces and complements the selection inside P. Therefore the sum of the group maxima plus p/2 cannot exceed M.

**b10.** Use two centres P=3 and Q=10, with respective groups

    (0,4) (1,5) (2,6)
    (7,11) (8,12) (9,13).

The seven cuts 3,10,14,15,16,17,18 cover their union H fourfold. Cut 14 is the symmetric difference of P and Q. With p,q the two centre weights and yᵢ the floors, a lower bound h for the weight on H is the maximum of

* p, q and the five other individual floors,
* (p+q+y₁₄)/2,
* the ceiling of (p+q+y₁₄+⋯+y₁₈)/4.

The two groups are disjoint outside H. Consequently h plus the two group totals is at most b. As before take one cut from each maximizing pair. Add either no central cut or one of the seven to the symmetric difference. Each point of H occurs in four of the eight choices, so the sum of the outer maxima plus h/2 is at most M. Here β=18. These tests exclude the final 94 records of b10.

## Bounds for two entire cubic parts

Let A be the cubic part of b24 or b25. For **all** residues with that cubic part up to linear changes of coordinates the weight is at most **696 for b24** and **728 for b25**. In particular b24 is impossible at 704, where an ordinary comparison using only the support moment bound leaves one phase. Both named representatives are excluded at 688. The uniform bounds themselves make no claim of attainability.

### A uniform even weight floor

All products in this paragraph are Boolean. Through degrees eight and nine the inactive indicator X agrees with (1+T)R(T), where R(T) is the sum of unordered products of two distinct ANF terms of T. Since T has degree three, only TR(T) matters in these degrees. It is the sum of all unordered products of three distinct terms. Terms with a repeated factor cancel and each triple of distinct terms occurs three times. Consequently the degree-nine part is fixed by A. The degree-eight part depends affinely on the 55 quadratic coefficients of T. In addition to the triples already present in A, only two cubic terms times one quadratic term can contribute.

Use the affine-by-quadratic moment matrix of X from the symmetric difference argument above. Its affine-by-affine block has fixed rank r, equal to six for b24 and four for b25. Let W consist of the homogeneous linear forms in its radical, hence of dimension 11−r. Restrict the rows of the larger matrix to W and take their images modulo the constant row. If their rank there is u then the full rank is h=r+1+u, since the constant row is nonzero by r>0.

The [checker](top_b688.py) builds these rows as affine expressions in the quadratic coefficients, eliminating the constant row by clearing one fixed pivot. For b24, vanishing on any hyperplane of W gives an inconsistent linear system in the 55 coefficients. All 31 choices are checked, so u≥2. For b25, vanishing on W itself is inconsistent, so u≥1. Thus b≥2h−r gives b≥12 for b24 and b≥8 for b25, irrespective of the lower terms.

### The last phase of b24

Use the [top-only comparison](top680.md) with the respective fixed reference word and vary all quadratic masks. Its automorphisms preserve A and suffice to cover odd phases regardless of the actual lower terms of T. On each chosen direction the eight phase restrictions are quadratic or lower, so the pair cost applies without using the actual T. Start at D=308 for both models, which is valid at every weight at least 688, and omit all inactive incidence tests. At any higher weight w one must also have

    D even,   D ≥ 1+7w/16+3b/4.

| Reference | After pairs | After support moments | Endpoint | After endpoint |
|---|---:|---:|---:|---:|
| b24 | 26,775 | 88 | w≥704 gives D≥318 | 1 |
| b25 | 39,630 | 9,029 | w≥736 gives D≥330 | 0 |

The remaining b24 mask 44015363887272 has e≤637 at D=318. The [support moment bound](moment688.md) gives c≥212. Thus equality at 212 is necessary.

Here is a general test for that equality. On the support of C let Vᵢ be the space of evaluations of polynomials of degree at most i and G(i,j) their pairing matrix in the monomial lists. Put K₃ and K₂ equal to the left kernels of G(3,3) and G(2,3) respectively, as spaces of polynomials. Their evaluations lie in the radical of V₃. Write a=rank G(3,3) and let d be the rank of the pairings of K₂ with quartics. Equivalently d=rank G(2,4)−rank G(2,3). The evaluations of K₂ have dimension at least d+1, since the constant is nonzero and orthogonal to all quartics. This gives c≥a+2(d+1). **At equality the evaluations of K₂ already span the entire radical of V₃.** Every element of K₃ must therefore have its vector of pairings with quartics in the span of the corresponding vectors for K₂.

For this mask a=174, rank G(2,3)=48 and d=18. The moments of orders through six are fixed by the phase. Use one binary unknown for each of the 330 moments of order seven. The pairing of any element of K₃ with a quartic is now an affine expression in these unknowns. Pairings for K₂ are known. Row reduction modulo their span gives a binary linear system. The [checker](top_b688.py) obtains a contradiction. It suffices to pair against monomials of degree exactly four since lower pairings already vanish. The constant polynomial may be omitted from the kernel bases here because its pairings all vanish as well.

This proves the two uniform bounds by divisibility of cubic weights by eight. For the actual b24 and b25 residues at 688, the 88 and 9,029 post-moment records all fail the additional inactive incidence and outside comparison.

## Reproduction

Run `bash verify_b688.sh` in this directory with NumPy 2 and GNU C++17 on a BMI2-capable x86-64 processor. Pass one or more model numbers for a subset. Full runs are compute intensive. The columns from **moment** to **left** partition the pair survivors. The slack is the maximum initial upper charge minus the larger of the pair and odd support lower bounds, before retesting budgets.
