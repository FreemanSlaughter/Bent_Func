# The nineteen minimum-128 classes at 640

Let T be an eleven-bit cubic of weight 640 with minimum hyperplane section weight 128. Exactly nineteen affine classes occur. Each fails the additional conditions in the [degree-nine reduction](progress624.md).

## Representatives

Use independent coordinates x=(x₁,x₂,x₃), a label u and seven further coordinates y. Put

    T=x₁x₂x₃+u(Σ xᵢ yᵢ + Σ y_{k+2j−1} y_{k+2j} + v),

where 1≤i≤k and 1≤j≤t. The list consists of the following families.

* Take v=y_{k+2t+1}, 0≤k≤3 and k+2t≤6. This gives twelve classes.
* Take v=x_{k+1}, k=1 or 2 and k+2t≤7. This gives seven classes.

Indeed on the light section u=0 the cubic has minimum weight and can be taken as x₁x₂x₃. The parallel section is balanced, differing from it by a quadratic or lower word. On the seven other variables split off t nonsingular pairs. Shift these by affine functions of x to remove couplings and linear terms there. The remaining y slopes are affine in x. Take independent linear parts x₁,…,xₖ by changes of basis and an accompanying translation in x fixing the active point at u=0. If their span includes 1 we may take the linear summand v of the first family. It absorbs all remaining affine terms. Internal x quadratics are removed by translating x on u=1 only, since contractions of the triple give all three quadratic coefficients. These shifts extend affinely by multiplying the shift by u.

Otherwise, after that last translation, summing over the unpaired y bits restricts x to k prescribed coordinate values. The triple plus an affine word must balance on this subspace. For k=0 its weight is odd, and for k=3 the subspace has size one. For k=1 the prescribed bit must be zero since a nonsingular quadratic on two bits does not balance. The residual slope on the other two bits is nonzero. A basis change there gives x₂, with any resulting quadratic multiple of x₁ absorbed by shifting y₁. For k=2 shift the two prescribed bits to zero on u=1. All new quadratic terms of the triple involve one of these bits and are absorbed into the corresponding y variable. The remaining slope must be x₃. In both cases the constant can be absorbed by translating the residual bit on u=1, absorbing the extra multiple of x₁ in y₁.

The [checker](check_small640.py) verifies the weights, maximum nonconstant Walsh magnitude 768 and separation by the joint invariant consisting of the absolute Walsh histogram, the number of periods and the rank of contraction of the cubic top.

## The phase cover

Use B,C,b,c,j,z₀,z₁ and e=3c+4z₁ as in [the phase comparison](phase576.md). With S the sum of the indicated number of largest absolute Walsh coefficients of the phase sign, require

    d₀=280+3b/4+j/2+z₀ ≥ 281+3b/4,
    144 ≤ e ≤ S(1024+d₀/2)/32−128−4d₀.

For each (k,t) remove the term uv from T to obtain a word T*. The odd phase q differs from T* by a quadratic or lower word. Use the [two-stage cover](phase608.md) for T*, in core coordinates x₁,u,x₂,x₃,y₁,…,y_{k+2t} from the low bit. The [generator](small640gen.cpp) keeps the swaps there and only uses derivative symmetries fixing u and preserving the first four covectors' span. It uses the same relaxed preliminary test at d₀=268. Free-variable shears and basis changes on variables outside this core preserve T*. All these transformations preserve the family T=T*+u times an affine word. Every direction h outside this core therefore satisfies ΔₕT=εu for some bit ε. Independent translation of the odd half and common character modulation are as in the earlier cover. No classification of the affine word multiplying u is needed after this step.

For each nonzero mask n on x, fix n·x and u as at 608, numbering sections 0,1,2,3 with u the high bit and section 0 inactive. Use the [joint section comparison](phase576.md) on each of these seven cuts. The four residue polars are unaffected by the omitted term. If m is the inactive B weight on section 0 of a cut, the seven m sum to 4b₀ where b=b₀+β splits by u=0,1. Require each lower bound for m to be at most b and their sum at most 4b. The driver scans even d₀ from 282 to 698, checking monotonicity and failure by the endpoint.

| k,t | Cover | Generator | Defect | Seven cuts |
|---|---:|---:|---:|---:|
|00|21|12|12|1|
|01|144|89|89|2|
|02|814|570|559|2|
|03|1361|1276|1261|0|
|10|84|51|51|3|
|11|837|518|514|11|
|12|3655|2709|2637|5|
|20|766|477|477|16|
|21|7696|5197|5123|63|
|22|28946|26278|25582|9|
|30|2225|1469|1462|61|
|31|19041|15124|15048|354|
|13|2742|2676|2631|0|

Each surviving record has every restricted phase rank six, a phase direction h outside the core with Δₕq=u, and exactly 1024 Walsh magnitudes 64 with the others zero. On seven y bits the phase on each fixed x,u has rank two, tested at x=0 since the polar is independent of x. Thus

    3(b+c)+4z₁+2j≤796,    b+c≤264

by evenness. The second inequality uses z₀≥1 as in the first.

## A derivative test allowing ΔₕT=u

On a cut write Zᵢ=0,X,Y,X+Y for the four T polars in order, X the pair on the remaining two x bits. The phase polars are Pᵢ=P₀+Zᵢ. Write Γ for divided square and Gᵢ=Γ(Pᵢ). As in [the section comparison](planes448.md) the four B and C sections are quartic or lower with fourth parts K+Γ(Zᵢ) and K+Gᵢ. Denote the C weights by dᵢ.

The polar radicals all contain h. If K contracts to zero along h, call the cut stationary. Then the h derivatives of B and C on the eight-bit quotient are quadratic or lower. Their polars Eᵢ and Fᵢ satisfy

    Eᵢ+Fᵢ=E₀+F₀+u(Pᵢ+εZᵢ),    Σ Fᵢ=X.

These are the [coupled-direction identities](nine544five.md) with the extra term εuZᵢ because T varies along h when εu=1. In detail, the differences of the integer lifts of Y₀ and Y₁, added and divided by four, have a quadratic part independent of the labels modulo two by the common fourth coefficients and degree-five divisibility. The sign lift contributes uPᵢ since its difference is zero or twice a sign. The difference of 2T is zero or 2−4T at h=0, contributing εuZᵢ. Summing the Fᵢ uses only the sign lift and gives P₂+P₃=X. These polar identities use the coefficients of quadratics, so label-dependent lower terms are immaterial. A nonzero Fᵢ costs dᵢ≥64 by the quadratic minimum. Likewise a nonzero E₀ costs m≥64.

Suppose the cut is stationary and E₀=0. If only one Fₜ is nonzero then Fₜ=X. For ε=0, the two u=1 derivative polars Eᵢ and Eᵢ+Zᵢ have rank six since they are among the four Pᵢ. Expanding the two indicators of derivative one and T=0 on each quotient as at [weight 608](phase608.md) gives

    β≥(1024−512)/4−256/8=96.

For ε=1, on each of labels i=2,3 the inactive T condition prescribes the h coordinate as a quadratic with polar Zᵢ. Substitute this into the corresponding B word. Since the h derivative is at most quadratic, we obtain an eight-bit word of degree at most four with fourth part

    Dᵢ = K+Γ(Zᵢ)+Zᵢ Eᵢ = K+G₀+Gᵢ+Zᵢ(Fᵢ+F₀).

Each nonzero Dᵢ costs at least 16 in β. With one nonzero Fₜ the sum D₂+D₃ is XP₂ or XP₀, both nonzero since either phase polar has rank six and X is a coordinate pair. Thus β≥16. Moreover, if Dᵢ=0 then some C section other than t weighs at least 64. Indeed if Fᵢ+F₀=0 this section is i with top G₀, and otherwise it is section 1 with top Gᵢ+XPᵢ=Γ(Pᵢ+X). All these divided squares cost at least 64 by [rank-six rigidity](last448.md).

## Every m reaches 64

If m=0 then K=0 and the cut is stationary. All dᵢ≥64 and one varying along h costs at least 88 by rigidity, impossible. Thus every m≥32 and b₀≥56.

If m=32 each dᵢ≥48 by the mean comparison m+dᵢ−mdᵢ/256≥64. If the cut is nonstationary, every dᵢ≥64 by the [translation test](class0.md). Otherwise one reaches 64 by ΣFᵢ=X. Hence c≥208, forcing b=b₀=56 and all seven m=32. The [active-flat argument](nine544five.md) then gives j≥20. Indeed all seven inactive x fibers have weight eight by inversion of the plane sums. Each plane is an affine five-flat, so the fibers are cosets of the same three-space and their offsets extend affinely across the missing point. On u=0 the B word is quartic or lower, so subtracting this affine six-flat indicator leaves the active triple indicator times an affine word on y. Correlating Y₀ against that sign on the active fiber gives 512≥6·128−8j−12·8. This exceeds the defect allowance for j.

Thus m≥48 everywhere, b₀≥84 and c≤180. On a cut with m<64 each dᵢ is positive. A nonstationary cut forces dᵢ≥48 by the same translation test, impossible. On a stationary cut E₀=0 and only one Fₜ is nonzero, since 2·64+2·32>180. We have c≥160. For ε=0 we already have β≥96, and for ε=1 both D₂,D₃ are nonzero since two dᵢ above 63 are impossible. Thus β≥32, contradicting b₀+β+c≤264.

Consequently b₀≥112 and c≤152.

## A zero C section must occur

On either u level the fifth part of C is x₁x₂x₃ R with R the rank-two polar on the seven y bits. Indeed the sign expansion modulo eight above degree four has just the terms pairing the cubic triple with R, while Y₁ contributes nothing at those degrees. In particular, every y fiber of C has the same fourth part across x on that level.

Suppose every C section on every cut is nonzero. Each level has weight w≥64. For w<80 every split must give 32 and 32 since the next positive section weight is 48. Thus w=64 and each of the eight x fibers has weight eight. The same affine-extension argument on all planes makes this level an affine six-flat, contradicting the nonzero fifth part. Hence both w≥80, impossible.

A zero C section forces K=Gᵢ for its index i. Such a cut is stationary and m≥64, with E₀=0 whenever m<88 by rigidity. Both levels of C now have zero pure y fourth part since all Gᵢ do so, by rank two on y. Thus each positive y fiber has weight at least 16. Also z₁≥8 by the rank-six zero cost.

## Stationary cuts at the endpoint

Every stationary cut must have a zero C section since otherwise c≥64+3·32. At least two C sections are positive since on each level Pᵢ and Pᵢ+X have different divided squares (their difference is XPᵢ). Therefore c≥64+32=96.

If a stationary cut has two zeros, there is one at each level. Since their Gᵢ agree, their phase polars coincide by [injectivity](typei512.md). Hence Z₂,Z₃ are 0 and X in some order. For ε=1 the inactive restriction at the label with zero polar has fourth part K, costing β≥32 even if E₀ is nonzero.

Suppose all cuts stationary. If c<128 there are two zeros on every cut and z₁≥16. Thus b≤148 and some m<88. On that cut E₀=0 and only one Fₜ is nonzero. For ε=0 this forces β≥96. For ε=1 both Dᵢ on u=1 have top K or K+XP₀ since all Zᵢ are 0 or X and Fₜ=X. These are both divided squares of rank-six polars. The eight-bit lower bound of 32 on each follows by adjoining a dummy variable. Thus β≥64, impossible.

For c≥128 we have b≤126 and β≤14. There is again a stationary cut with m<88. If only one Fₜ is nonzero then β≥16, impossible. Otherwise c≤152 forces two zeros. We have already treated ε=1 for such cuts. For ε=0 one of the u=1 labels has Zᵢ=0. When T is constant one there this need not give any cost. Use both labels as follows. Both nonzero F polars must have rank two since 96+64>152. In expressing Eᵢ=Pᵢ+Fᵢ+F₀, replace Fᵢ+F₀ by the complementary pair plus X if necessary. In either case one can arrange at most one nonzero F in that pair. Since adding X or Zᵢ to Pᵢ preserves rank six, both Eᵢ and Eᵢ+Zᵢ have rank at least four. The same indicator count gives β≥128−256/4=64, impossible.

## A nonstationary cut

If such a cut exists, then on either u level the derivative of C along h has nonzero cubic part. Its degree is at most three because h annihilates the y polar R. Write these derivatives on the nine-bit quotient as V₀,V₁. The sum of their cubic parts is x₁x₂x₃. Indeed Δₕq=u makes the phase sign flip precisely on u=1. In taking both differences (h and u), the Y₁ lift contributes no cubic modulo eight by integer divisibility. The sign difference divided by four contributes the cubic of q on u=1 after ignoring its constant term.

Each V has weight at least 64, so c≥128. Since z₁≥8 we get c≤142 by b≥112 and evenness. Both V therefore have minimum weight 64 by the cubic gap, with affine six-flat supports and volume tops. The two normal three-spaces intersect in a plane contained in the x covectors since their volumes sum to the x volume. Indeed two volumes meeting in at most one dimension have a sum supported on their whole joint space by contraction, while for two common factors those factors divide the sum.

The two derivative supports therefore project onto parallel lines in x. Each projects onto exactly two points since neither normal space can be the whole x space. The corresponding C level has at least 64 points above that line, leaving fewer than 16 anywhere else. Every positive y fiber costs 16, so the C supports project to those same lines. There are three cuts whose masks annihilate the line direction. Each has two zero sections. Hence z₁≥16, b≤116, β≤4 and on each of these cuts m≤4·116−6·64=80. The preceding stationary-cut argument for two zeros applies on any one of them. This finishes the proof.

Run with assertions enabled in the degree11 folder.

    mkdir -p /tmp/small640
    g++ -O3 -march=native -std=c++17 small640gen.cpp -o /tmp/small640/gen
    g++ -O3 -march=native -std=c++17 -shared -fPIC phase576bounds.cpp -o /tmp/small640/lib.so
    python3 check_small640.py /tmp/small640/gen /tmp/small640/lib.so /tmp/small640
