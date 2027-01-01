# Weight 1152, the triple and zero quadratic classes

Use the rank-six hypotheses in [the varying matrix calculation](vary1152.md) with 36 active and 28 inactive indices. Retain the budget, active parity bit P and common-frequency charges there, allowing a nonzero cubic on the internal coordinates. In particular, in units of one 32-point cell the budget is 361/14. On an active cell one may charge at once 3/56 per P point and the common-frequency estimate, by 324−X²≥192P+4(18−gX), g=(−1)^F.

Suppose the common cubic on the five internal bits is a single triple, on the three v coordinates. Write u for the other two. Translate v by an affine function of the six x bits in each function to remove its pure quadratic terms relative to δ(v), the indicator of zero. The two translations differ by a constant. Both functions take the form

    δ(v)+vᵀN(x)u+γ(x)u₁u₂+L(x)·v+H(x)·u+B(x).

The two class maps (N,γ) are affine and have common linear part. The L and H are quadratic or lower, with matching polar parts in J and F. The constant B has quartic C in x. Here we exclude both class maps constantly zero.

Use subscripts to specify J or F on labels L,H. Write j=wt(J)/32 and h=wt((1+T)F)/32. In each counted cell the cost is at least 1/8, or 3/8 if L≠0 and H=0, or 1/2 if H≠0. A zero class has a sign coefficient of magnitude 3/4 at frequency (L,H), and 1/4 at the other seven frequencies with the same u projection.

The [triple estimate](z2.md) applies directly to J, by taking the three labels L_J and the constant H_J·u+B_J on the eight coordinates x,u. In particular j≥14. If H_J≠0 then j≥16. Indeed a nonzero H_J costs 3/8 extra per occurrence, so only weight 16 needs discussion. The vector H_J then has the support of a single minimum quadratic, an affine four-flat. Any L_J component independent of that scalar costs at least eight additional positions outside, contributing at least 8/4. Otherwise B_J is one at least three times outside by [the support facts](radical6.md), each costing 3/4 extra.

## When H_F vanishes

Set φ=T(−1)^F and let e_k be the sum over active x of the squared w Fourier coefficient at frequency (k,0) of the F sign, w=(v,u). Thus e_k=36/16+m_k/2, where m_k counts active x with L_F=k. The [disjoint-frequency estimate](radical6.md) and Cauchy for each nonzero k give

    7(j+h)/4 ≤ 37/8 + e₀/8 + 2∑_{k≠0}√e_k.                     (1)

Indeed the shifted identity gives 7(j+h)/4+1/8≤4 E[φ X]+2ρ−4·36/64−1, and disjoint Fourier supports give at most 8+e₀/8 at k=0 for the two correlation terms together. Since ∑e_k=36, (1) gives j+h<20.38 (take e₀=36/16 and equal remaining energies, the bound decreasing in e₀). In particular H_J vanishes, as a nonzero affine map would cost at least 8+3·32/8=20 for J alone.

Let r be the dimension of the value span of L_J. Modulo this span L_F is affine, so any nonzero projection would be active on at least twelve inactive indices by the rank-six Walsh count. Then j+h≥14+3.5+3=20.5. Thus L_F too is in the span. For r=0 we get e₀=36·9/16, excluding j+h≥17.5. For r=1,2 all but at most 2^r−1 of the seven nonzero frequencies have m_k=0. The respective upper bounds in (1) give j+h<18.24,19.52, by again minimizing e₀ and equally distributing the remaining m_k. But the triple estimate gives j≥15.5,16.5 respectively. For r=3 the three-component argument there gives j≥17, impossible as well.

## The two-bit label H_F

Write n,q for its nonzero counts on inactive and active x, and m for the largest multiplicity of any single value on active x. The following are necessary.

    j + 7/2 + 3n/8 + (5(36−q)/2 + 3(36−m))/28 ≤ 361/14.      (2)

In fact in every active cell with H_F=0 there is a coefficient at zero of magnitude at least 1/4, giving 5/56 by the zero-frequency estimate. In addition on each active cell P has weight at least two if H_F differs from a fixed constant. To see this, the degree-four terms of P on w with all three v bits are the common terms from X/8 in that degree, plus the product of the v triple and H_F·u from expanding the sign of F. The other terms cannot give higher degree. A mismatch gives weight at least two by minimum distance. Thus at least 36−m cells cost a further 3/28.

Here is the [finite comparison](check_simple.py) for (2). If a scalar component R of H_F has half-rank i and R+T has half-rank k then i+k≥3. Its counts n_R,q_R satisfy

    n_R+q_R=32−s·32/2^i,     q_R−n_R=4+t·32/2^k,

for s,t in {0,±1}. When i+k=3 and both biases are nonzero their signs are opposite, since their polar images then split the six-space and T has negative bias. The corresponding H_J component weighs at least 32−32/2^i. When the value span of H_F has dimension two, enumerate the three scalar profiles. Then n and q are half the respective sums and m is the largest of 36−q and the three values q−q_R. Use j≥8+3/16 times the sum of the three component minima, and j≥16 whenever any polar is nonzero. All these profiles fail.

For one independent component, m=max(q,36−q). The surviving rows, with the remaining upper allowance above (2), are

| i | n | q | j lower bound | Allowance |
|---|---|---|---|---|
| 0 | 12 | 20 | 14 | 9/14 |
| 1 | 4 | 12 | 16 | 19/14 |
| 1 | 6 | 10 | 16 | 9/14 |
| 2 | 6 | 26 | 17 | 15/14 |
| 2 | 10 | 30 | 17 | 5/14 |
| 3 | 0 | 36 | 18.5 | 53/14 |

We use three further charges, taking care when replacing frequency estimates. On H_F=0 a nonzero L_F on an inactive cell costs an additional 1/4. On active cells with H_F=0 a zero L_F improves the zero-frequency charge by 9/28. On any group of l active cells with identical label (L_F,H_F), one may replace their previous frequency charges by (13.5l−32√l)/28 at their common peak. The P surcharge is unchanged.

For i=0, j<15 forces H_J=L_J=0. Thus L_F is affine. On H_F=0 its nonzero occurrence would cost at least 6/4 on inactive cells. Indeed H_F=0 has sixteen active and sixteen inactive points. Its restriction of T is balanced of rank four. On any hyperplane of it eliminating the radical gives rank four, while any other such restriction remains balanced. Hence at least six points are inactive. Thus L_F vanishes there, and the improved zero-frequency charge gives a contradiction.

For i=3 the label H_F is constant and nonzero on active cells. Thus φ is supported in Fourier space on one u frequency above the nine x,v bits. The shifted estimate using the unmodified 2ρ≤8 gives 7(j+h)/4≤37/8+2√(8·36), hence j+h<22.05. Any nonzero inactive L_F is impossible. The [quadratic vanishing property](v.md) now makes L_F constant on the active set, and the common peak charge for 36 cells contradicts (2).

It remains to handle i=1,2. Write S for the scalar component of H_F in its unique nonzero direction and R for the corresponding H_J component. The budget forces H_J to have only this direction, since any extra affine component costs at least 3·32/8 above eight. Similarly R must have minimum weight 16 or 24 respectively. Take r independent components of L_J modulo the span of R. Every nonzero combination weighs at least eight outside R if i=1, or at least four if i=2. Indeed that count is half the sum of its own weight and the weight after adding R, minus half the weight of R. The extra J cost over 8+3·wt(R)/8 is at least one quarter the outside union size. Thus r≤2 for i=1,n=4 and r≤1 otherwise, by summing these bounds for all combinations.

On S=0 the matching r components of L_F determine all the others linearly. Otherwise a combination is affine modulo S and is nonzero on at least 12−n inactive cells there. Its extra cost (12−n)/4 exceeds every corresponding allowance. To justify this affine assertion, any combination lying in the span of R on J differs from the same multiple of S on F by an affine function.

For i=2 at least thirteen active indices on S=1 share a peak, contradicting their allowance with no previous frequency charge. For i=1 and r≤1, among at least 24 active indices on S=0 at most four can have L_F=0 by the improved charge. The others, at least twenty, share one nonzero label. Even after replacing the original 5/56 per index this contradicts (2). Finally i=1,r=2 forces n=4 and at least twelve outside positions in J, so j≥17. The remaining allowance is just 5/14. At most one of the 24 active cells with S=0 has L_F=0.

On R=0 the three nontrivial L_J combinations modulo R each weigh exactly eight, since their weights are multiples of four and the sum is at most 26 by j≤17+5/14. Hence each such combination and its sum with R have weight 16 overall. All seven scalar combinations of R and the two labels are therefore minimum quadratics. Their polar planes meet in a common line, or lie in a three-space. The three-space case is impossible, since the complement of the union has size 36 by the seven weights and would have to be a multiple of eight. Thus the planes have a common line, and the proof in [the balanced triple case](v.md) shows that all three labels have a common linear factor after an affine shift. Write R=ab, taking a,b affine forms. Since S differs from R by an affine function and is minimum too, S=(a+α)(b+β). On the half a=α the two selected L_F labels are affine in x there. Every nonzero affine function on this half has at least two inactive points, by the rank of the restriction to a four-flat (which is at least two). Since S=0 on this half and only one inactive departure is affordable, the two labels vanish on it. This gives at least sixteen active indices with S=L_F=0 by the rank-four hyperplane count. The improved charge excludes this last possibility.
