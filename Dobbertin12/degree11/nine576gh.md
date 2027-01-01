# Excluding classes G and H at 576

Use [the phase records and costs](phase576.md). Write the two label pairs as x=(z,u) and y=(a,c), with the coordinate c distinguished from the weight c. The two models are

    G    T = z(ab+cd)+u(bc+ae)
    H    T = z(ab+cd)+u(ce+af).

There are two nine-bit cuts, fixing x or fixing y. In either cut T vanishes on label zero. Write A,D for the respective B weights there, and L for their intersection weight. On one such cut use m for its inactive weight, Pᵢ and Zᵢ for the four phase and residue polars and dᵢ for the C weights. Thus the fourth parts of B on zero and C on i are K and K+Γ(Pᵢ). Write e=3c+4z₁.

## Incidence calculation

For each record the [checker](check_nine576gh.py) scans the same budget pairs as the phase test, with upper bounds B* on b and E* on e. Use the two lower bounds on A,D there. In addition, enumerate eight-dimensional inactive cuts as in [class I](nine576i.md), using every three-dimensional normal space on the core bits for which a coset of the perpendicular space lies in T=0. Extend each coset by all free coordinates. For each use the [class J weight floor](nine576j.md) with c bounded by the largest even integer up to E*/3.

Write M for the matrix of all these sets, starting with the two nine-dimensional sets, against inactive core points. If w counts B ones in each free fiber then

    Mw ≥ Y,   0 ≤ w ≤ 2^(11−d),   Σw ≤ B*,

where d is the core dimension and Y lists the weight floors. First use the four groups of eight-flats whose fractions on x=0 and y=0 are respectively (1/2,1/4), (1/4,1/2), (1/2,1/2), (1/4,1/4). Their respective maximum incidences on the four regions neither, y alone, x alone and both are bounded by the rows

    20 14 36 24
    20 36 14 24
     4  9  9 18
    50 25 25 16

as checked directly. Thus if Sᵢ are the four group sums of floors then S₃≤9B*+9L. Bound L below also by A+D−B* and zero. Each of S₁,S₂ is at most 36B*−12L, their sum at most 50B*−2L and S₄ at most 50B*−17(A+D).

The remaining tests use [stored nonnegative integer multipliers](nine576gh.json) p on rows of M. They were obtained using the HiGHS solver through SciPy and rounding scaled dual solutions. The checker reads the multipliers in the order of its comparisons. With N=10⁶ check

    pY − 2^(11−d) Σⱼ max(0,(pM)ⱼ−N) ≤ N B*.

This follows by multiplying Mw≥Y by p. A violation is certified entirely by integer arithmetic. There is no need to assume optimality of any multipliers.

## What the comparisons leave

The records all have spectral magnitudes zero and 64. Hence 3b+e≤908. Use the representative with affine terms in q removed by modulation. Call a free direction coupled to a cut if the phase difference along it is a nonzero linear function of the two labels alone. A direction of this kind is common radical for all Pᵢ of that cut. The [derivative identities](phase576last.md) apply with the label coordinates chosen so that its slope is the high bit. In particular the sum of the four derivative polars of C, when those derivatives are quadratic, is X=Z₁. It is nonzero in either model since the label polars are distinct.

* Nine of 636 G records and 48 of 5401 H records have B*≤12 and E*≤809. The latter bound also follows from the unused-direction moment. Every other G record is excluded. On each of these small records a cut has a coupled direction with all four polar ranks six. Here m=0 by the quartic minimum. Each C word costs at least 64, and so at most 76 since c≤268. By [rank-six rigidity](last448.md) they all ignore the direction, contradicting the polar sum.
* Another 45 H records have E*≤616 and a cut with a coupled direction and all four polar ranks eight. Every difference Γ(Pᵢ)+Γ(Pⱼ) there has multiplication rank nine on linear forms.
* The last 18 H records have all four polar ranks six on both cuts. All other records have been excluded by incidence.

In H, on each of the three nonzero labels of either cut, T has rank four and weight 192. Thus X has rank four.

## The 45 records

The [phase charges](phase576.md) for a rank-eight section of weight 0,32, or at least 48 give respective e costs of at least 80,128,168. If a word vanishes then all others cost at least weight 48 by the pair test, since a volume would have multiplication rank five and the difference has rank nine. Otherwise at least two weights are 32, since 128+3·168>616.

Contraction by the coupled direction h of the four fourth parts is common. It vanishes if a word vanishes. With two weights 32 the fourth parts there are volumes. A common nonzero contraction would give a shared three-dimensional factor space, contrary to multiplication rank nine of the difference. Thus in all cases the four derivatives are quadratic or lower on the eight-bit quotient.

Their polar sum has rank four. Hence either one weight is at least 96 or two are at least 64, by the quadratic weight formula applied to the derivatives. Without a zero the costs are at least 288+3·128 or 2·192+2·128. With a zero they are at least 80+288+2·168 or 80+2·192+168. Each exceeds 616.

## The 18 records

On one cut two independent free directions are coupled with independent slopes. On the other just one nonzero free direction is coupled. On the former cut all fourth-part differences have multiplication rank at least seven on linear forms, and for a suitable division of the four labels into two pairs every difference between opposite pairs has ranks nine and at least 22 on linear and quadratic forms. On the latter cut all differences have first rank eight.

The incidence test leaves only these budget ranges.

    B*≤46
    86≤B*≤110     E*≤648
    129≤B*≤142    E*≤520

In the middle range, substituting A,D≥56 excludes E*≥648. Substituting A,D≥64 excludes E*≥624.

### A stationary direction is impossible

Fix any coupled direction h and label it as above. Call h stationary if contraction of K by h vanishes. Write Eᵢ,Fᵢ for the polars of the B,C derivatives on the eight-bit quotient in this case. As in the [coupled-direction calculation](nine544five.md),

    Eᵢ+Fᵢ = constant form + highbit(i) Pᵢ,    ΣFᵢ = X.

Write s for the half-rank of E₀ and rᵢ for those of Fᵢ, with Σrᵢ≥2. A derivative of half-rank j costs its parent at least Rⱼ with R=(0,64,96,112,120).

If m=0, then each dᵢ≥64. Two sections varying along h would each cost at least 88 by rigidity, impossible with c≤302. Hence only one Fᵢ is nonzero and E₀=0.

For i=2,3 put

    pᵢ = min(r₀+rᵢ, r₁+r₅₋ᵢ).

The half-ranks of Eᵢ and Eᵢ+Zᵢ are at least 3−s−pᵢ. Indeed in the identities above one may replace F₀+Fᵢ by the complementary sum plus X. Adding X or Zᵢ to Pᵢ leaves it one of the four phase polars. A lower bound t on these half-ranks forces at least

    U(t) = max(0,80−128/2^max(0,t))

inactive B ones on label i. This follows by expanding the product of the indicators of derivative one and T=0 on the quotient. The inactive set has 160 points and the two derivative sign sums have absolute values at most 256/2^max(0,t). For m=0 this gives t=3 on both labels and b≥128, incompatible with c≥256.

For positive m the checker uses an extra comparison. If E₁ is neither zero nor X, label 1 alone costs at least U(1)=16. Otherwise substituting E₁ for E₀ in the derivative identity gives the additional half-rank lower bound 3−p₅₋ᵢ. Consequently b−m is at least

    β = min(16+Σᵢ U(3−s−pᵢ), Σᵢ U(3−min(s+pᵢ,p₅₋ᵢ))),

summing over i=2,3. The checker tries all five half-ranks from zero through four.

* If 0<m<64 then s=0 and all dᵢ are positive by the rank-six comparison. In every case 32+β+Σ max(32,Rᵣᵢ)>302.
* Otherwise b≥max(64,Rₛ)+β. Bound e below by three times that same C sum. Also allow one zero where rᵢ=0, charging 32 for its zero count and requiring weight at least 48 on each other section by multiplication rank at least seven (a volume has rank five). The resulting e floor exceeds 520. It exceeds 648 whenever the b floor is at most 110.

This excludes stationarity for every coupled direction on either cut.

### The smallest budget

We now have m>0 on each cut. At m=32 every dᵢ must be at least 64 by the [rank-six invariance test](class0.md), since the common contraction is nonzero. Hence c≥256 gives b≤46 and the budget scan must allow this value of c. In the two larger budget ranges c≤216, so there both m are at least 48.

If B*≤46 both m equal 32. The two B supports on the zero labels are affine five-flats meeting in at least 18 points, hence coincide. They are contained in x=y=0. Take a coupled h of the first cut. The derivative ΔₕB is cubic or lower globally, since T ignores h and the integer lift Y₀ modulo eight has degree at most four. On the quotient by h, the restriction to x=0 is δ(y)α, and to y=0 is δ(x)α. Here δ indicates the zero pair and α is a nonconstant affine function of the six remaining coordinates. Indeed inside the seven-flat x=y=0 the support has codimension two and h is not a period by nonstationarity.

Subtract (δ(x)+δ(y)+1)α from the derivative. The result vanishes on both zero labels. Every monomial therefore contains at least one x and one y bit. On any pair x,y both nonzero the derivative is affine in the remaining six bits. It must vanish on T=0 there, since otherwise the five-flat T=0 costs at least 16 additional inactive B ones, beyond the 32 already counted. Write T on the pair as the linear form ℓₓᵧ. The derivative's linear part in the six bits is therefore in the span of ℓₓᵧ. But this linear part is the slope of α plus a bilinear function of x,y. Summing over the three nonzero y shows that the slope belongs to the span of the three ℓₓᵧ for every nonzero x. At x=(1,0) this span is generated by b,d, and at x=(0,1) by e,f. Their intersection is zero, a contradiction.

### The two larger budgets

Use the cut with two coupled directions. We claim c≥208. Since contraction by a coupled h is nonzero, all four words are positive. If a word weighs 32, its volume has a factor detecting h. By the [opposite-label projection bound](nine544mixed.md), each opposite word costs at least 64. Indeed reducing the two multiplication ranks modulo that factor gives eight and at least 14 on eight variables, so each level costs at least 2(1+8)+14=32. No second word weighs 32 since a common nonzero contraction would give shared volume factors. Hence c≥32+48+2·64.

Otherwise c<208 would require three words of weight 48. Two opposite such words have a common factor in their fourth parts by the [same argument](nine544mixed.md). Briefly each fourth part is abQ with Q of rank four modulo a,b. If the contraction detects the factor plane, the resulting cubic has a unique factor in that plane. Otherwise the contracting direction annihilates the plane and the resulting cubic is a triple containing that plane. Equal nonzero contractions thus force intersecting factor planes. This contradicts multiplication rank nine between opposite labels.

We now have e≥624, excluding the last budget range. On either cut m<64 implies all dᵢ≥48 by [invariance](class0.md). Write Wᵢ for the six-dimensional image of Pᵢ and Gᵢ=Γ(Pᵢ). If K and K+Gᵢ both have factors then every such factor belongs to Wᵢ. Otherwise projecting away a factor outside Wᵢ would leave the other form equal to Gᵢ, which has no factor. The two factor spaces are disjoint for the same reason. They both divide the common nonzero contraction by h since h annihilates Wᵢ. At m=48 both forms would have two factors if dᵢ=48, impossible in a cubic. Then c≥224, so m cannot be 48.

Hence both m are at least 56. Incidence now gives e<648, so c<216. They cannot both reach 64 as e≥624. Take a cut with m=56 or 60. At least two dᵢ are 48. We finish using the Kasami–Tokura forms.

### A support argument for H

It remains to exclude a section with m=56 or 60. Write K for its fourth part, Pᵢ for the four rank-six polars, Wᵢ for their six-dimensional images and Lᵢ=K+Γ(Pᵢ) for the fourth parts on the C side. Each coupled direction h annihilates every Wᵢ. Stationarity was excluded, so contraction by h gives the same **nonzero** cubic on K and each Lᵢ.

A weight-48 quartic has top abR, where a,b are independent and R has rank four modulo their span. Its nonzero contraction either is a triple containing a,b, or has just one factor in their span. In fact if h acts nontrivially on that span choose a(h)=1, b(h)=0 and change the four coordinates of R by multiples of a to make them vanish on h. The contraction then equals bR. Otherwise it is a triple divisible by ab.

If m=60 then K is the sum of volumes on two disjoint four-spaces A and B. Suppose dᵢ=48. The contraction cannot involve both volumes, for two disjoint triples have no common linear factor and their sum has none by bidegree. Thus it is a triple in A, after interchanging A,B. Both factors a,b of Lᵢ lie in A. Modulo a, Γ(Pᵢ) becomes the volume on B, so a lies in Wᵢ. Otherwise Pᵢ retains rank six in the quotient, and its divided square has no factor. The projected volume also shows B⊂Wᵢ. Repeating with b gives Wᵢ=B⊕⟨a,b⟩ and Γ(Pᵢ)=vol(B)+abS for a two-form S on B. This S has rank four since the coordinate complement dual of Γ(Pᵢ) within Wᵢ is nonsingular, as one sees in paired coordinates. Completing a,b by c,d in A, we get Lᵢ=ab(cd+S), of quotient rank six, impossible.

If m=56 then K has at least one factor k. Suppose again dᵢ=48. All factors of K and Lᵢ lie in Wᵢ. Indeed projection modulo any outside factor would keep Γ(Pᵢ) factor-free, while it would equal the other projected form, which either vanishes or retains a factor. The two factor spaces meet trivially. Since h annihilates Wᵢ, both divide the common nonzero cubic contraction. Hence K has exactly one factor and, by the low-weight forms, is a sum of two volumes on spaces meeting in the line of k. Its support space, meaning the smallest covector space on which it is written, has dimension seven.

Modulo k the image of Lᵢ is Γ(Pᵢ mod k), a volume on a four-space in Wᵢ mod k. The six-dimensional support space of Lᵢ must contain k, since otherwise projection preserves its dimension and form. Its intersection with Wᵢ therefore has dimension at least five, counting k and lifts of the projected volume. Consequently K is supported in Wᵢ plus at most one further direction. Its dimension is seven, so Wᵢ is contained in its support space. For any chosen coupled direction h we have

    Wᵢ = supp(K) ∩ ker h.

With two independent coupled directions, some nonzero combination annihilates all of supp(K), contradicting the exclusion of stationarity. With only one coupled direction, two weights of 48 would give identical polar images Wᵢ,Wⱼ. The difference of divided squares on this common six-space has even multiplication rank on linear forms, since pairing the output with one more linear form gives an alternating matrix. The difference is nonzero, so extending to nine variables adds three to the rank. This contradicts the checked rank eight and finishes H.

Use the outputs of the [phase computation](phase576.md), with assertions enabled.

    python3 check_nine576gh.py /tmp/phase576/cost.so /tmp/phase576
