# A rank obstruction for a nine-flat of weight 64

Let T be an eleven-bit Boolean polynomial of degree at most three, of weight w congruent to eight modulo sixteen, with minimum hyperplane weight m at least 256. **If T has a nine-flat of weight 64, then w≥696.** At equality there is exactly one affine class. The [section cuts](nine648.md) force such a nine-flat when m=256 and w is 680 or 696. Thus the boundary m=256 contributes no class at 680.

## A bound independent of the phase

Label the nine-flat by (s,t)=(0,0). Its restriction is a minimum word, so after an affine change of coordinates it is the indicator δ(x) of x=0 on three bits x, ignoring six more bits y. Every parallel section is δ plus a quadratic or lower correction. The three nonzero labels have pure y polar matrices P₁, P₂, P₃ summing to zero by the degree bound.

Each of those three weights is at least 192 by adjoining the initial nine-flat. The [sign sum calculation](nine648.md) gives the following restrictions.

| Section weight | Sign sum | Possible pure y ranks |
|---:|---:|---:|
|192|128|0, 2|
|208|96|4|
|8 modulo 16|±16, ±48|6|

In detail, if the pure y rank is 2k, complete its k products and sum over the remaining y directions. The sign sum is zero or 2^(6−k) times a three-bit sign sum restricted to the flat specified by the remaining couplings. On the whole triple the sum is ±2 or ±6. On a proper flat its magnitude is at most four. For k=3 there is no residual coupling. These facts give the table and also rule out all weights strictly between 192 and 208.

At least one of the three weights is eight modulo sixteen since all are multiples of eight. Its rank is six. If the other two weights were both 192, their ranks would sum to at most four. This contradicts subadditivity of rank. Hence

    w ≥ 64 + 192 + 208 + 232 = 696.

## Classification at equality

Use y=(a,b,c,d,e,f). The unique representative is

    T = δ(x) + s[ab+(1+x₁)c] + t[cd+ef] + stc.

Order the three nonzero labels (1,0), (0,1), (1,1) by increasing weight. Subadditivity now forces the ranks 2,4,6. The images of the first two matrices in the dual space are complementary since their sum is invertible. Thus their forms can be taken to be ab and cd+ef, respectively. Translate y by linear functions of x to remove the mixed columns of the first form on a,b and of the second on c,d,e,f. These shifts are simultaneous because the supports are disjoint.

The second section of weight 208 needs the full three-bit sum of magnitude six, so it has no residual coupling. The section of weight 192 requires magnitude four and therefore exactly one independent coupling. A basis change on x and a symplectic change on c,d,e,f put this coupling in the form x₁c. A symplectic basis can start with any chosen nonzero covector. The third section has the sum of the first two correction polars, including mixed columns.

Finally translate x independently on the first two nonzero labels by a linear function of s,t to remove their internal x pairs. The three derivatives of δ have independent quadratic parts spanning those pairs. The third label then also has no internal x pairs in its correction, since the three correction polars still sum to zero. The [checker](check_boundary680.py) enumerates all affine completions with the required sign sums. There are 8, 16 and 64 respectively, each a single orbit under y translations. These translations can be chosen independently at the three nonzero labels, which form an affine basis of the label plane. A translation at the zero label leaves δ unchanged. This proves uniqueness without adding an affine output word.

The displayed model has weight 696 and maximum nonconstant Walsh magnitude 368, attained only at t. Thus m=256. Run `python3 check_boundary680.py` with NumPy 2 to check the section tables, affine completions and full transform.

## Phase comparison for the class at 696

Use the [phase comparison at 672](high_t672.md). In coordinate order x₁,x₂,x₃,a,b,c,d,e,f,s,t the disjoint triples of cubic monomials are

    (x₁x₂x₃, sab, tcd)     and     (x₁x₂x₃, sab, tef).

Thus the dual of the third divided power is cd+ef of rank four. The [Gram argument](upper968.md) gives b≥6, and the [nine-flat argument](../spectral/cubic.md) gives c≥80. For even d₀ we have 4d₀≥4+7·696/4+3b=1222+3b. Therefore d₀≥310. Use the allowances

    b ≤ floor((4d₀−1222)/3),     240 ≤ e ≤ floor(S(1024+d₀/2)/32)−128−4d₀,

with S(k) the sum of the k largest absolute Walsh coefficients of the odd phase. The upper bound on e decreases and is below 240 at d₀=1000 by Parseval.

The [preparation](phase_boundary680.py) uses the [signed Walsh comparison](boundary640.md) to obtain affine symmetries of T. Only the verified changes of basis enter the calculation. The [generator](gen_t672.cpp) translates the odd phase to remove the eleven independent quadratic contractions of the cubic. For the remaining 44 quadratic parameters take the projection to pairs of coordinates outside x₁,c,s (mask 545), as in the [two-stage enumeration](high_t672.md#phase-cover). This gives two blocks of dimension 22. The program checks invariance of the projection kernel and covers each fibre using a subgroup of the corresponding stabilizer. Repetitions are allowed.

The [cut generator](cuts_t672.cpp) finds thirteen inactive eight-flats. The maximum multiplicity is seven. The [screen](screen_boundary680.cpp) performs the same individual, incidence and pair tests as the [earlier implementation](screen_t672.cpp). Two changes speed up the calculation.

* In units of 16 let v be the absolute phase spectrum. Parseval gives Σv²=16384, so at most 1024 entries reach four. Since k≥1179, the kth largest entry is an integer between zero and three. Therefore S(k)/16 equals the minimum of hk+Σ(v−h)₊ over h=0,1,2,3. Any h gives an upper bound and equality holds at the kth entry. All four sums fit in signed sixteen bits since Σv≤√(2048·16384). Every hundred thousand records the checker compares all allowances with the histogram method.
* For any fixed cut the same quadratic polar is added on all eight labels. Thus the first polar determines all the others. The cache uses that entire first polar as the key and keeps cuts separate.

Of 60,313,463 mask records, 60,311,705 pass the spectrum check. The first incidence check retains 60,063,033. Only 472 pass the pair comparisons.

Run `bash verify_boundary680.sh` from this directory to include the phase calculation. It requires GNU C++17, Python 3 and NumPy 2.

### Weights outside the thirteen flats

Every flat in the incidence calculation lies in t=0. At least six inactive errors occur on t=1 alone. To prove this, take Y=(1+T)B. On t=0 the word Y has degree at most seven. Indeed the section of T depends on only seven coordinates and the [second binary digit](b21_672.md) determined by that polynomial uses no others. Its arbitrary quartic correction times 1+T also has degree at most seven. Thus on t=1 the eighth part of Y is exactly the contraction of the ninth part of Y by t. Its dual in ten variables is cd+ef. The same Gram argument on this ten-flat forces at least 4+2 errors there.

The [last comparison](post_boundary680.py) recomputes the spectrum of every remaining mask. Keep each allowance between the pair lower bound and the largest e passing the incidence test. If yᵢ is the individual floor for inactive flat i, require

    b−6 ≥ max(max yᵢ, Σ yᵢ / 7).

Index the flats in generator order starting from zero. Form the two lists of pairs

    (0,4), (1,5), (2,6)       and       (7,8), (9,10), (11,12).

The four flats obtained by taking one pair from each list cover no point more than twice. The checker verifies this for all nine choices. Their four floors must therefore sum to at most 2(b−6).

Of the 472 masks, 462 fail the bound with sevenfold incidence and the other ten fail the four-flat bound. **The unique class with m=256 at 696 is excluded.**
