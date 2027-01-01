# Coupled slopes and the last affine restriction

We exclude rows **10 through 17** of [the original list](open1024.csv). The first seven fail a joint comparison of residual slopes. In row 17, cancellation of a quartic forces the radical bit of the paired half to be affine on a six-flat.

## Normalization and enumeration

Use the [balanced comparison](balvar8.md) and [shared mixed coefficients](detthree1024.md). Integer costs are 504 times the earlier prices. The ceiling is 18·3128 = 56304. Write

    F = tuv + z(bu+cv) + Vv + Uu + Mz + A₀.

Here x consists of class bits b,c,t and five residual bits y. The labels V,U,M are quadratic or lower in x, and A₀ has fourth part Γ(q), the divided square of the index polar. The second residue J has the same form in its own class coordinates. The origins can differ by translations. Corresponding labels have the same degree-two parts, hence the same changes of residual slopes along any class direction. Distinguish the label U from the mixed corrections U₀,U₁ below.

Let P,R,S be the residual label polars in the displayed order. Use coordinates A,Y,B₀,C₀,D₀ on y, with masks 1,2,4,8,16. We may take

    Q = AY,    q = Q+bB+cC+tD′,    T = q+z,

where B,C,D′ form an ordered basis of the span of B₀,C₀,D₀. The radical of Q must pair nonsingularly with the three class directions. Translate A,Y by linear functions of the class bits to clear their couplings. Translate the last three coordinates by class forms to clear any remaining products of class bits, and absorb the affine part of q into z. These changes preserve the residual polars and the shared changes of slopes. The shear in z adds the same quadratic parts to corresponding labels. They also preserve the frequency estimates, with the distinguished z direction fixed.

The [joint checker](check_fulljoint.cpp) orders the ten quadratic monomials by increasing numeric mask of their two variables. It tries every polar triple having the seven prescribed pairs of half-ranks before and after adding Q. The mask order is P,R,P+R,S,P+S,R+S,P+R+S. It takes every ordered pair B,C of distinct nonzero quotient forms. To avoid repetitions take orbits under elementary additions to either of A,Y of the other, and to any of the last three covectors of any other basis covector. These transformations preserve the polar Q. The same normalization clears any resulting couplings in its factor plane. Keep B,C modulo that plane and eventually try all four completions D′. The orbit search uses only actual changes of coordinates and makes no transitivity assumption.

## One set of slope changes for both residues

For a=b+2c at t=0 put N=V+cq and W=U+bq. A slope is the linear part remaining after removing the squarefree lift of the polar. Use n,w for the slopes of N,W at a=0 and w₁ for the slope of W at 1. Let i be the b-change of the slope of V and j the c-change of the slope of U. Put k equal to the c-change for V plus the b-change for U. The latter b-change is w₁+w+B. Adding the corrections cq,bq gives

| a | slope of N | slope of W |
| --- | --- | --- |
| 0 | n | w |
| 1 | n+i | w₁ |
| 2 | n+w+w₁+k+B+C | w+j |
| 3 | n+w+w₁+i+k+C | j+w₁+C |

For example, the slope at 2 of N is n plus the c-change of V plus C. Both n and w occur in this entry. The checker also reconstructs this table from the individual label changes on every tuple reaching the refinement.

For J write u,v,r for the three slopes on class zero in V,U,M order. The radical bit for each class is λ=bV+cU+tM+bct with labels of J. On a=1,2,3 at t=0 its slopes are

    u+i,     v+j,     u+v+i+j+k.

The four slopes of λ at t=1 have xor k. For a prescribed polar and slope, the least weight is the smaller of the truth table weight and its complement. At class zero, use 63 times the sum of those minima for the seven projections. Indeed a nonzero label vector contributes 252 and occurs in four projections. On the other classes use 8·504 plus 126 times the minimum weight of λ. The function joinJ minimizes over u,v,r and independently over three of the four slopes at t=1, with the last determined by the xor. All constants are relaxed independently.

## The four affine classes of F

The mixed uv coefficient of the integer Walsh half X is −4t+8(U₀+zU₁) modulo 16. Here U₀ has degree at most two with residual polar H, and

    U₁ = L + (β+1)b + (γ+1)c + e     at t=0,

with e replaced by ε at t=1 and L linear in y. The checker encodes β+2γ as a two-bit integer. On an affine class, put

    G = (N+c)(W+b) + U₀ + (q+1)U₁,     I = U₀+qU₁.

Let s count the common zeros of N,W, p be the weight of G, and d count ones of I on those zeros. With r wrong inactive constants there, use the [mixed coefficient bound](detplane1024.md)

    126(32−s) + 252r + max(126p, 108p+9(M₀−36r)) + 108 max(0,d−r).

Here for the rank pairs (Iₘ,Kₘ) and h equal to 1 when a≠0 and 0 otherwise,

    A′ = 32 Σ (2^Iₘ + h·2^Kₘ)    over m=4,…,7,
    B′ = 128 (2^I₄ + h·2^K₄),
    M₀ = max((16+2h)s−A′, 18s−B′−64(1−h)).

Minimize over all nonnegative integers r, relaxing the upper bound s. It suffices to try the floor of max(0,(M₀−2p)/36) and the next integer. The expression decreases up to the crossing and increases afterwards.

For a first test, fix the two slopes and try both constants for each label. The degree-four part of NW vanishes in these rows. The checker verifies this by parity on the whole cube and on the five coordinate hyperplanes through zero, for the product of the two quadratic lifts. Thus the cubic part of G comes from NW+QL. If nonzero it gives p≥4. If the complementary two-form has rank four use p≥6. Indeed under a basis change such a cubic is equivalent in top degree to y₁(y₂y₃+y₄y₅). Its derivative in the first direction has weight at least twelve, at most twice the original weight. The identification with the complementary two-form uses contraction with a volume form in dimension five.

Since G+I=bc+U₁ on common zeros, p+d is at least the number m of such zeros where bc+U₁=1. Substitute the cubic floor for p and max(0,m−p) for d. This is safe because a unit increase of p costs at least 108 and can save at most 108 on d. Tabulate the resulting minima over constants for each pair of slopes, L and constant mismatch bit.

## The paired half and the finite comparison

On t=1 put λ=M+bV+cU+bc. Completing the pair gives the inactive error E=A₀+UV+qλ. For the active mixed parity coefficient G′ we have, up to a constant irrelevant to the polar,

    δ = E+G′ = λ+U+V+U₀+(q+1)(b+c+U₁).

The [paired price](pairvar8.md) is at least 16·504 + 126(wt E + wt G′). Hence we may charge 126 wt δ over baseline. Its cubic part, with products here taken in the exterior algebra, is

    QL + bP′ + cR′ + bcK,
    P′ = P+BL+βQ,     R′ = R+CL+γQ,     K = k+βC+γB.

For each nonzero direction take the derivative. For half-rank r of its quadratic polar the weight of δ is at least (64−64/2^r)/2. For clarity, let the direction be (v,i′,j′) on y,b,c. The polar has the form

    G₀ + bX′ + cY′ + bcZ′,
    G₀ = i′P′+j′R′+ιᵥ(QL),
    X′ = ιᵥP′+j′K,     Y′ = ιᵥR′+i′K,     Z′ = K(v),

where ι denotes contraction. If Z′=1, completing the pair gives half-rank 1 plus the half-rank of G₀+X′Y′. Otherwise the half-rank is at least that of G₀ plus the dimension of the span of X′,Y′ restricted to its radical. This follows by splitting off a nonsingular block of G₀ and pairing the remaining independent couplings. For a nonzero cubic we also have the elementary minimum 16.

Combine these bounds over the parameters i,j,k,L,β,γ,e,n,w,w₁. All preliminary exits use minima over the omitted choices, discarding only totals strictly greater than 56304. On every surviving tuple L belongs to the span of A,Y, checked by assertion. Thus QL as a Boolean product is quadratic or lower. For each D′, ε and each of the 1024 choices of H, sum the four five-variable quadratic minimum weights of δ with polars

    S+P+R+bP+cR+H + pol((Q+D′+bB+cC)(L+ε+βb+γc)).

Take the larger of this sum and the derivative bound. At the same H recompute the affine prices from actual G,I by trying all four pairs of label constants and all 64 affine corrections of U₀, independently within each class.

| Row | Polar and coupling orbits | Preliminary tuples | Tuples after refinement |
| --- | ---: | ---: | ---: |
| 10 | 4 | 1632 | 0 |
| 11 | 4 | 0 | 0 |
| 12 | 19 | 0 | 0 |
| 13 | 4 | 0 | 0 |
| 14 | 19 | 640 | 0 |
| 15 | 19 | 0 | 0 |
| 16 | 19 | 64 | 0 |
| 17 | 42 | 64 | 64 |

The refinement counts input tuples admitting at least one choice of the new parameters. It does not count their extensions. In row 17 the preliminary bound already suffices for the following argument.

## Row 17 forces a six-flat

The [final checker](check_fulllast.py) reads the surviving tuples directly. Write B=B₀, C=C₀, D=D₀. They all have P=AB, R=AC, S=AD, k=0, and the same price decomposition

    J ≥ 38808,    affine F ≥ 8496,    paired baseline = 8064.

Before charging any paired errors this leaves 56304−55368=936. For some bits α,ρ,γ′,τ,μ,ν the degree-two parts of V,U on t=1 are

    V₂ = AB + b(B+αA) + cH′ + μbc,
    U₂ = AC + c(C+ρA) + bH′ + νbc,
    H′ = B+C+τY+γ′A.

Indeed i=B+αA, j=C+ρA and w₁+w+B=H′ in the output. These changes of slopes persist from t=0 to t=1. Allow the pure class terms μbc,νbc freely. They multiply AC,AB respectively in the fourth part of UV.

Put P₀=bB+cC. Then q=AY+P₀+D′ on this half, D′=D modulo B,C and

    λ = AP₀ + AD + bf + cg + rbc + affine

for residual linear forms f,g and a bit r. The cross terms with H′ cancel. In qλ, the possible fifth-degree terms disappear since P₀²=P₀ and A²=A as Boolean words. Thus E has degree at most four. A nonzero E on seven bits has weight at least eight, costing at least 1008. Consequently E vanishes.

The fourth part of A₀ is AYP₀+bcBC. Expanding E in the Boolean ring and retaining its fourth part gives

    AP₀(D′+D) + AY[b(f+τB)+c(g+τC)]
       + bc[(α+μ)AC+(ρ+ν)AB+Bg+Cf+rAY].

For example, the b-only term in the fourth part of UV is τbABY. The two copies of bABC cancel. In qλ the product (AY)(AP₀) equals AYP₀ and cancels the corresponding term of A₀.

Look first at the b-only and c-only terms without Y. They force D′=D, since D′+D lies in the span of B,C and its exterior products with both vanish. The terms containing Y then give f=τB and g=τC modulo A,Y. In the bc coefficient, the BY,CY and AY terms force both Y coefficients and r to be zero. Thus **λ is affine on t=1, A=τ**. This deduction allows both values of each pure class coefficient μ and ν. As an independent check, the truth-table enumeration tests 16 choices of α,ρ,γ′,τ, four of μ,ν, four of D′, and 2048 of f,g,r. Of 524288 cases, all 64 with vanishing fourth and higher parts have the required affine restriction. Lower terms omitted in the enumeration do not affect either property.

## Final frequency estimate

On the 64 indices of this six-flat, the active u,v mean of 18 times the sign of F is 9 times the sign of λ, since E=0. Test against that sign, extended by zero. Its normalized Fourier absolute sum on the eight index bits is one, as it is a character times a flat indicator. At z frequency zero this gives an upper bound of 128 for the X term. At z frequency one the [correlation adjustment](manybal8.md) leaves at most 2·64. In detail, for m occupied frequencies and a collection of tests of total squared norm s, Cauchy and the correlation loss give 8√(ms)−8m≤2s. This applies simultaneously with the t=0 tests since they have disjoint index support, so the squared norms add. No paired error charge is needed here.

Use just 7/9 of the active estimate, whose multiplier is 504/56=9, as in the [paired comparison](pairvar8.md). The additional cost is at least

    7(9·64 − 128 − 2·64) = 2240 > 936.

Thus row 17 also fails. The final bound is 57608 against 56304. This proves the exclusion of all eight rows.
