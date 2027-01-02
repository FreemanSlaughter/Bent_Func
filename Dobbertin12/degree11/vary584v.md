# Three varying-radical classes at weight 584

Let J be a quartic on eleven bits with fourth part Γ(Q), where Q is alternating of rank ten. Write J=B(x)+zL(x) with z the radical bit and x on ten bits. Affine equivalences of J fix the radical direction, so they act by affine maps on x together with z ↦ z+affine(x)+constant. Thus the polar rank of L, the rank of pol L+Q on the core, and the multiset of weights of the transverse sections z=affine(x) are invariants.

**Theorem.** If wt J=584 and L is nonzero, J belongs to **exactly one of three affine classes**. With σᵢ elementary symmetric and p(u)=⌈wt(u)/2⌉, representatives are

| Class | B | L | Sections | wt L | rank pol L | rank(pol L+Q) |
|---|---|---|---|---:|---:|---:|
|I|1+σ₃(x)+σ₄(x)|x₁(1+x₂+x₃+x₄+x₅)|232, 352|256|2|10|
|II|1+σ₃(x)+σ₄(x)|σ₁(x₁,…,x₆)+σ₂(x₁,x₂,x₃)+σ₂(x₄,x₅,x₆)|232, 352|384|4|6|
|III|[m≡0 or 3 mod 4], m=p(x₁,…,x₆)+p(x₇,x₈)+p(x₉,x₁₀)−2|1+σ₂(x₁,…,x₅)|260, 324|384|4|6|

In classes I and II the form Q is the polar of σ₂(x). In class III it is the polar of m mod 2, with all off-diagonal entries one inside the blocks of sizes 6,2,2. The listed sections are the lightest transverse section and its complement. The classes are distinct by the rank of pol L and by the least section weight. The numbers of transverse sections of least weight are 4, 2, and 54. This classifies J alone. Compatibility with the Walsh conditions is treated separately.

In the [twelve-point description](split10.md) of the core, x corresponds to the odd subset (x, parity x, 1) modulo complements. In class I, L indicates even parity on the pair {1,12} and on the disjoint four-set {2,3,4,5}. In class II, L=N(T₁)+N(T₂) for the disjoint triples T₁={1,2,3}, T₂={4,5,6}, where N(T) indicates that the three positions of T do not carry equal values. In class III the first block has seven positions x₁,…,x₆ and their parity, and L indicates that the first five positions hold 0, 1, 4, or 5 ones.

All finite statements below are verified by the [checker](check_vary584v.py). The two space searches are repeated without pruning by an [exhaustive scan](check_spaces584v.cpp).

## Admissible radical differences

Put m=wt L and let d be the polar rank of L on the core. As in the [affine case](r10pairs.md), a constant L=1 gives weight 1024 and a nonconstant affine L gives

    wt J = 512 + 2 wt(B on L=0) ≥ 512+4·46 = 696,

since each point of L=1 carries exactly one of the two values and the hyperplane L=0 is a union of two eight-flats on which Q is nonsingular, each of weight at least 46 by the [eight-bit minimum](quartic8.md). For d>0 the same count gives

    584 = m + 2 wt(B(1+L)).

The product B(1+L) has sixth part Γ(Q)·pol L. The checker recomputes its [Gram floors](r10pairs.md) 32,42,42,40,50 at d=2,4,6,8,10 from the 512 simultaneous normal forms. The possible weights of a quadratic of polar rank d are 512±2^(9−d/2) and, for d<10, 512. Comparing (584−m)/2 with the floor leaves

    (d,m) = (2,256), (2,512), (4,384), (6,448), (8,480).

The next two sections exclude (2,512) and (8,480).

## Balanced L

Let m=512, d=2, so L=ab+c for independent affine coordinates a,b,c, and wt(B(1+L))=36. The zero set of L is the union of the four parallel seven-flats a=α, b=β, c=αβ. Their common direction V is the kernel of three independent linear forms. Its Q-radical has dimension one or three, so Q has rank six or four on V.

At rank six each seven-flat splits along the radical bit into two six-flats with nonsingular Q. Each carries at least eight ones by the [six-bit minimum](../spectral/degree9.md): the linear Gram block on the support is the inverse polar, of rank six, the weight is even, and the constant row lies in the radical. The total is at least 64.

At rank four the three normals are totally isotropic for the inverse polar. Choose paired coordinates with Q=ap+bq+cr+ef+gh. On each seven-flat the restriction of B is a word of degree four on seven bits with fourth part efgh. By the Kasami–Tokura theorem its weight is 8, 12, 14, or at least 16, and a word of weight eight indicates an affine three-flat. The four weights sum to 36, so at least three flats carry weight eight. Such a word depends only on e,f,g,h. But the coefficient of pef in the restriction is the value of a plus a constant coming from the cubic part of B, because apef is the only term of Γ(Q) containing pef. Among any three of the four pairs (α,β) both values of α occur. This is a contradiction, so **m=512 is impossible**.

## Rank eight

Let d=8, m=480, so wt(B(1+L))=52. The checker finds that a normal form with d=8 and floor at most 52 has rank(pol L+Q) in {2,4,6} and that Q is nondegenerate on the radical N of P=pol L. Take y on N and x on the Q-orthogonal complement, so that

    Q=Q₈(x)+y₁y₂,   L=L(x),   P nonsingular on x,   ρ=rank(P+Q₈)=rank(P+Q)−2 in {0,2,4}.

L depends on x only since m≠512, and wt L=120 on x, so L vanishes at 136 values of x. Write B=B₀+y₁B₁+y₂B₂+y₁y₂B₁₂. Since Γ(Q)=Γ(Q₈)+y₁y₂q₈ with q₈ the sum of the monomials of Q₈, the words B₁,B₂ are quadratic or lower and B₁₂ has polar Q₈. Hence any two of the four sections Bᵧ differ by a quadratic or lower word, and their sum is B₁₂. Let sᵧ be the restriction of Bᵧ to L=0.

**Each section.** Bᵧ(1+L) has degree at most six in x, so wt sᵧ is even. Its Gram matrix on constant and linear evaluations has zero constant row and linear block G(u,v) equal to the top coefficient of uvΓ(Q₈)P. For every normal form above the checker finds G nonsingular. The eight linear rows are then independent on the support, and the constant row is nonzero and lies in the radical, so wt sᵧ≥10 by the [moment bound](../spectral/zero.md).

**Two sections.** Let R be quadratic or lower on x, different from 0 and L. Then

    Σ(−1)^R + Σ(−1)^(R+L) = 2(136−2 wt(R on L=0)) ≤ 160,

by the [two-rank comparison](gap564.md). Hence two different sᵧ have weights summing to at least 28.

**Four sections.** Two disjoint pairs of different restrictions would cost 56>52. So either all four sᵧ coincide, or exactly three do. In the first case each has weight 13, which is odd. In the second case let a≥10 be the common weight of the three. The fourth has weight 52−3a and

    wt(B₁₂ on L=0) ≤ a+(52−3a) ≤ 32,    4 wt(B₁₂ on L=0) = 272−Σ(−1)^B₁₂−Σ(−1)^(B₁₂+L).

The first sign sum has magnitude 16. The second is 0 or ±2^(8−ρ/2), and at ρ=0 the value 256 would mean B₁₂=L, contrary to the difference. So the weight is at least 64 at ρ=0 and at least 48 at ρ=4. At ρ=2 it is at least 32, with equality only if the second sum is +128. Thus

    ρ=2,   a=10,   the fourth section has 22 points disjoint from the ten,   Σ(−1)^(B₁₂+L)=128.

**The last case.** The ten points span affinely and sum to zero, by the Gram matrix. Move them to 0, the eight units, and the all-ones vector. Then G is the matrix of ones off the diagonal, its own inverse. Write P=Q₈+a∧b for covectors a,b. For covectors c₁,…,c₄ the top coefficients of c₁c₂Γ₃(Q₈) and of c₁c₂c₃c₄Γ₂(Q₈) are the Pfaffians of their Gram matrices under Q₈⁻¹, by checking on a symplectic basis. Since Γ(Q₈)Q₈=Γ₃(Q₈) modulo two,

    G = (1+λ)Q₈⁻¹ + uvᵗ + vuᵗ,    u=Q₈⁻¹a,  v=Q₈⁻¹b,  λ=Q₈⁻¹(a,b).

P is nonsingular exactly when λ=0, by the determinant of I+Q₈⁻¹(abᵗ+baᵗ). So Q₈⁻¹=G+K with K=uvᵗ+vuᵗ, and nonsingularity gives uᵗGv=0 by the same determinant. Then KGK=0, hence Q₈=G+GKG and P=Q₈(G+K+K)Q₈=Q₈GQ₈=G. Put u′=Gu, v′=Gv. Since L vanishes at zero and the units, L=σ₂(x). Since B₁₂ has polar Q₈ and equals one on the ten points, B₁₂=1+Σ_{i<j}(Q₈)ᵢⱼxᵢxⱼ and

    B₁₂+L = 1+w,    w=Σ_{i<j}(u′ᵢv′ⱼ+u′ⱼv′ᵢ)xᵢxⱼ = (u′·x)(v′·x)+Σᵢu′ᵢv′ᵢxᵢ.

The required sum forces wt w=192, so w=1+(u′·x+1)(v′·x+1) and u′ᵢv′ᵢ=u′ᵢ+v′ᵢ for every i. This forces u′=v′=0, contrary to ρ=2. As a direct test the checker runs over all 10795 planes spanned by u′,v′. For the 5355 with G+u′∧v′ nonsingular it confirms Q₈GQ₈=G and finds wt(B₁₂ on L=0) in {64,96,104}, never 32. Hence **d=8 is impossible**.

## The minimal transverse section

Replace z by z plus an affine word to minimize b=wt B. As in [the proof at 564](gap564.md) the unnormalized transform D of L(−1)^B satisfies

    |D(a)| ≤ D(0)=584−2b,    mean D²=m.

Ten-bit weights are multiples of four, so b≤284 at m=256 and b≤280 at m=384,448. The ten-bit lists through 284 have 1,1,1,1,3,2,3,5 classes at weights [232](quartic10.md), [260, 264](form10.md), [268](b536.md), [272](form272.md), [276](form276.md), [280](form280.md), [284](form284.md). The checker recomputes the weight, the degree, and the fourth part Γ(Q) of all seventeen representatives from their truth tables.

Conversely every J of weight 584 with L≠0 has a transverse section of least weight. An affine map of the core takes it to one of the seventeen representatives, and then D(0)=584−2b is the absolute peak of D. So it suffices to list, for each representative, all L with the required D(0) and no larger |D(a)|.

## Rank two

Here L indicates an affine eight-flat. For each core the checker tests all 697004 flats. The table lists the flats with the required D(0) by the absolute peak of D.

| b | Model | Required D(0) | Flats by peak |
|---:|---:|---:|---|
|232|1|120|13860 at 120|
|268|1|48|30 at 120|
|272|1, 2|40|21 and 3 at 120|
|280|2|24|2 at 120|
|284|1, 3|16|1 and 4 at 120|

The other ten cores have no flat with the required D(0). Only b=232 gives minimal sections. The 13860 flats there are a single orbit of the symmetric group on the twelve positions, which acts affinely and preserves B. The checker verifies this by generating the orbit of the class I flat under a transposition and a twelve-cycle. The count is 66·210, a pair and a disjoint four-set.

## Ranks four and six

As at [544](vary544.md), the sign of L has normalized transform 2^(−d/2)S on a linear d-space R of slopes, where S is a bent quadratic sign on R with S(0)=1. With F the unnormalized transform of the indicator B,

    Σ_{v∈R, v≠0} F(v)S(v) = −N,    N=b+2^(d/2)(b+m−584),

so N=5b−800 at d=4 and N=9b−1088 at d=6. Conversely a bent S with this sum defines L of rank d and weight m with wt(B+L)=584−b. For every core with b≤280 the checker lists all d-spaces whose absolute sum of F is at least N by the [five-plus-five projection](vary568.md), then all quadratic signs attaining −N by the [extension test](gap564.md). It keeps the bent ones, reconstructs L, and computes D. At b=232 the search is run on all spaces, without the clique reduction used at earlier weights.

| b | Model | Rank 4 spaces | Quadratic signs | Bent, by peak of D | Rank 6 spaces | Quadratic signs | Bent |
|---:|---:|---:|---:|---|---:|---:|---:|
|232|1|23892|9240|9240 at 120|14652|13860|0|
|260|1|274|147|126 at 120, 21 at 64|1373|0|0|
|264|1|137|0| |282|0|0|
|268|1|95|20|20 at 120|602|0|0|
|272|1|64|21|21 at 120|161|0|0|
|272|2|63|6|6 at 120|231|0|0|
|272|3|11|0| |107|0|0|
|276|1|36|3|2 at 120, 1 at 64|162|0|0|
|276|2|1|1|1 at 64|106|0|0|
|280|1|13|1|1 at 120|51|0|0|
|280|2|36|0| |160|0|0|
|280|3|1|0| |37|0|0|

At rank six the only quadratic signs reaching −N are the 13860 at b=232. Each has sum zero on R, so none is bent and **d=6 does not occur**. At rank four every sign found is bent. A section is minimal only when the peak equals 584−2b. This happens for the 9240 pairs at b=232 and the 21 pairs of peak 64 at b=260.

The 9240 words L at b=232 are distinct and form one orbit of the twelve-point permutations, the orbit of the class II word. The count is the number of unordered pairs of disjoint triples. The 21 words at b=260 are distinct and form one orbit of the permutations of the seven positions of the first block, which preserve B. They are the choices of five positions among seven. Both orbit statements are verified by generating the orbits.

Together with the preceding sections this proves the theorem. The checker also recomputes, for each representative, the weight of J on eleven bits, the weights of all 2048 transverse sections by direct summation, both polar ranks, and the absolute values of D. Their multiplicities are

    I:   0,8,16,24,40,48,120 with 320,420,168,60,28,24,4,
    II:  0,8,16,24,32,40,48,64,120 with 200,450,228,30,36,30,12,36,2,
    III: 0,32,64 with 802,168,54.

## Independent scan

The second program lists all 53743987 linear four-spaces and all 53743987 six-spaces by reduced bases, with no projection or pruning. For each core through weight 280 it counts the spaces with absolute sum at least N, every quadratic sign with S(0)=1 and sum −N by a Walsh transform over the linear terms for each quadratic part, and the bent ones among them. All 72 counts agree with the table.

## Status for the Walsh problem

The classification alone does not exclude w=584. The [balanced comparison](balanced584v.md) gives the following.

| Class | t=1024 | t=992 | t=1056 |
|---|---|---|---|
| I | excluded | open | open |
| II | open, P is one label and H an odd set of labels in L=1 | open | open |
| III | open, same necessary conditions | open | open |

The same comparison excludes, at t=1024, [every orthogonal rank-two model on the minimum core](family584v.md) of weight at least 592.

Class I has the rank pair (1,5) of [the pair bounds](r10pairs.md) and classes II and III have (2,3). The bounds there are 652, 656, 692 and 764, 640, 804 for t=992, 1024, 1056, so they do not apply at 584.

## Verification

Run in the degree-eleven folder with NumPy 2 and assertions enabled.

    python3 check_vary584v.py
    g++ -O3 -march=native -std=c++17 check_spaces584v.cpp -o /tmp/spaces584v
    python3 check_vary584v.py --dump | /tmp/spaces584v

The first command takes about twelve seconds and the scan about two minutes. The script **verify_584v.sh** runs these and the balanced checks. Its output is recorded in [the transcript](quartic584v_checks.txt).
