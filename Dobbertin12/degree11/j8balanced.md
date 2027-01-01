# Excluding the last balanced model at weight 560

Assume the [degree-eleven conditions](allranks.md) with t=1024, w=560. The [earlier exclusions](progress560.md) leave only the [rank-eight model](rank8_560.md). We show that it cannot occur. In particular **balanced T requires w≥564**. This does not treat t=992 or 1056.

## Two correction words on the core

Take x on eight bits, y on two and z on one. Use binary polynomials unless an integer lift is indicated. Set

    L=σ₂(x),  b=1+σ₃(x)+σ₄(x),  Q=y₁y₂,  B=b+LQ,  J=B+zL.
    T=q+z,  q=L+Q+η,  M=Δ_z F=L+φ.

Here η is affine and the [translation along the odd half](boundary532.md) allows φ affine on x alone. Indeed the sum of the polars of q and L has image the y covectors. Put D=F₀+qM. This is F at T=0. Write a,i for the X values at T=1,0, and cⱼ=(−1)^(q+j) Zⱼ. Define

    u=a−i,  v=a+i,  c=c₀+c₁,  l=c₀−c₁,
    P=(v−2+4M)/8,  π=(a−2(−1)^(D+M))/8.

The quotients here and below are reduced modulo two. For an integer approximation to Z take

    S=L−2b, with the value changed to 2 at x weights 1 and 8,
    d=(−1)^Q,  R=(−1)^(L+Q),  χ=(−1)^η,  K=−RS,
    Z*=χ((−1)^z d−2S),  Gⱼ=Rd+2(−1)^j K.

Then Gⱼ≡1+4(B+jL) modulo eight. The normalized transforms of d and S have respectively four coefficients of magnitude 1/2 and ten of magnitude 1/4, and otherwise vanish. Hence Z* has half-integral normalized coefficients. As in the [sparse lift at 548](bal548.md), the corrections

    V=(Z−Z*)/8,  Vⱼ=(cⱼ−Gⱼ)/8,  W=V₀+V₁

have degrees at most four, four and three. Indeed every coefficient of order k≥5 in Z−Z* is divisible by sixteen from the character expansion. Next v+Z₀+Z₁ is congruent to

    2−4M−4χS+8(P+W)   modulo sixteen.

The coefficients of order at least three vanish modulo sixteen by the [sum-channel divisibility](bal548.md). Expand M=L+φ−2Lφ in integers and S≡L−2b modulo four. Also F₀+B is quadratic or lower. Thus, modulo quadratic and lower terms, we have

    P=b+L(η+φ)+W,    D=b+L(η+φ)+Qφ,    U:=D+P=W+Qφ.

In particular U is cubic or lower. Write n=wt V, o=wt(V on J=0), p=wt P. By the [eight-bit quartic table](quartic8.md) the four y sections of each of P,D have weights 2 modulo 4 and at least 46. Each section has at least ten ones on each level of L by the sixth-part Gram argument of [the model classification](rank8_560.md), applied to its products with L and 1+L. By the [small-weight argument](r10b45.md), p=184 or p≥216. At 184 all four sections coincide with the symmetric minimum up to a common affine isometry of the polar of L.

## Local comparisons

The [shared checker](j8base.py) uses the [two-channel inequalities](bal10.md). At each frequency exactly one normalized coefficient of each pair

    (−χRu,χRc),   (v,χRl)

is ±1, and the other vanishes. Put u′=(−1)^M u and v′=(−1)^M v. In the local states on the X side multiply a,i by (−1)^φ. This replaces M by L in the residues, without changing D,P,π or u′,v′. With stars denoting these modulated values, enumerate all

    |a*|≤18, a*≡2−4(D+L),    |i*|≤16, i*≡4D    modulo eight,
    |cⱼ|≤17, cⱼ≡1+4(B+jL)    modulo eight.

Use the exact L counts on both sides, and the counts of (L,B,G₀,K) on Z. At least one i vanishes by balance of f. In addition to the two energy equalities the checker uses

    |Σv*|≤1024,  Σc+|Σu*|≤32768,  32|Σu*|≤Σu²,  32Σc≤Σc².

Modulation shifts frequencies. The occupied counts in the first channel still sum to 1024, and the sign of q has all transform magnitudes 32. These facts give the last three inequalities. Write γ=(−1)^L and use hats for unnormalized transforms on ten bits. For a word f with normalized spectrum in {0,±1}, any integer multiplier A and θ≥0 give

    1024 Σ Af − θ Σ f² ≤ 1024 Σ (|Â|−θ)₊.                    (1)

This follows termwise in frequency space. Applying it at θ=0 gives |Σγv*|≤16384 and |Σγg|≤2048 for g=u*,c,l, since the latter multipliers reduce to d up to a signed character. For g=c,l one also gets |Σ Kg|≤2560 and |Σ Rdg|≤2048. Further Z tests in the certificates take f=χRg with g=c,l and A=χR times a mask constant on the prescribed Z classes. These inequalities require only the individual spectra. They do not assume disjoint supports after shifting one spectrum.

For each bound the checker takes a nonnegative integer combination of the inequalities. Any coefficient of the scaled objective left uncovered is bounded by the maximum residual in its group, multiplied by 1024 for each of X,Z. A negative bound on the zero objective proves infeasibility. This is [the same verification rule](check_bal10.py) used in the earlier work. The [main certificates](check_j8.json) give

| Hypothesis | Consequence |
|---|---|
| None | n≤249 |
| p=184 | n<192 |
| p=184 and n≥128 | o<44 |
| n=0 | p≤305 |
| n≥128 and o≥44 | p<272 |
| n≥128 and o≥58 | p<248 |
| n≥192 and p≥216 | wt U<192 |
| n≥192 and wt U=128 | p<244 |
| Same and p=240 | 252<wt D≤272 |

At p=184 use also |Σ(16P−6)v′|≤51200 from the [symmetric minimum](r10b45.md). By the [low-weight theorem of Kasami and Tokura](cubicfactor.md), n=0, n=128 or n≥192. In the last case U is zero or the indicator of an affine seven-flat. We handle [n=0, p=184](j8minimal.md) and [n≥192, U=0](j8heavy.md) separately.

## The cost at n=128

The support of V is an affine seven-flat. When its direction contains z, W=0 and the projection on the core is a six-flat. Its projection on x is an a-flat C with 4≤a≤6. Then

    o=64+2^(6−a) Σ_{x in C, L=0} (1−2b) ≥64−2^(6−a)(a+1)≥44.

Indeed the support of b on L=0 consists of the ten points I given by zero, the units and the all-ones vector. Every nine are affinely independent.

Otherwise V is the graph of an affine z over a seven-flat H on the core, and W indicates H. Minimizing over graph choices gives

    2 min o = 128 + Σ H(1−L)(1−2B) − max |hat(H L (1−2B))|.

All permutations of I act affinely, since the unique dependence involves all ten points. They preserve L. For example, the Gram block of the affine evaluations on I gives the inverse polar, and the values of L on an affine basis fix the lower terms. They change b by L times an affine word by the [kernel computation](rank8_560.md). All four y labels can be permuted affinely and Q changes by an affine word. Thus these actions preserve the minimum cost, since one can adjust the graph of z.

Represent H by equality of two affine maps into three bits, one on x and one on y. Their lists of values on I and on the four y labels each sum to zero. Conversely any such lists extend. The two linear images together must span the three bits. Up to common affine relabeling and y permutation the second list is 0000, 0101 or 0123 in integer notation. Sort the first list and keep its minimum under the common affine relabelings preserving the second multiset. The [checker](check_j8.py) finds 207 types. Each costs at least 44 and all but two cost at least 58. This excludes p=184 for n=128.

## The remaining enumeration

In order, use H=0 for n=0, H=W for n=128, and H=U for n≥192 with U nonzero. Every nonzero H is a seven-flat indicator of one of the above types. First put H in representative position, then translate x so that

    P = b + H + Lβ(y) + E    modulo quadratics,

where β is linear and E=0 in the first two cases, E=Qφ in the third. Indeed the cubic x term L times a linear form is removed by translating b, since the contraction of its fourth part is the polar of L times the contracted polar. Translation of H changes it by a quadratic or lower word. We may also translate y to put a lightest section first. These operations preserve the absolute spectral sums below, since γ changes by a signed character. The graph cost was bounded **before** these translations. In the third case the actual U may now be any translate of H.

Use caps 304, 272 or 248 according to the table, rounding with 4 dividing p. For the third case 244 suffices. The [enumerator](check_j8scan.cpp) first tests the y=0 section through weight cap/4. Split x into six and two coordinates. Try all 32768 homogeneous quadratic parts on the six bits. Transform each of the four slices. The four affine slopes on six bits must sum to zero and the constants are free. The sum of the four signed coefficients must be at least 256−cap/2. Pruning by the sum of absolute maxima cannot lose an admissible choice.

For the other y sections add the H differences, β(y)L and arbitrary affine corrections on x to the first section. In the first two cases the three new slopes must sum to zero. In the third allow them independently because of E. Try both constants on each section. The first section is lightest, so each new weight must lie between its weight and the cap minus three times that weight.

Group candidates by case, weight and the nineteen bounds

    |Σ(i−16P)v′| ≤ Σ |hat(γ(i−16P))|,    −2≤i≤16.

These are (1) with θ=0. The scan tests 2268, 427 and 81 records respectively above p=184, with repetitions. It uses the weaker common bound o≥44 after the scan for n=128. One group in the last case needs further information, at p=240 with right side 109056 at i=6. For each record in this group try all eight translates of H for U. Within the required interval for wt D, the only value of wt(P+U) is 268. For every such translation, (1) with f=v, A=(−1)^(M+D) and θ=8 gives

    1024 Σ (−1)^D v′ − 8 Σ v² ≤ 12877824.

The right side can be calculated with γ in place of the sign of M because their ratio is a signed character. The integer comparisons exclude every group, completing the balanced exclusion. Run [the verification script](verify_progress576.sh) to reproduce the calculations.
