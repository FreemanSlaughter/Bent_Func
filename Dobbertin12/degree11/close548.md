# Excluding the balanced model at 548

At polar rank ten in degree eleven, **t=1024 and w=548 cannot occur together**. Use the [balanced reduction](bal548.md). In particular V=0 and P=Cᵣ has eight e labels. The small weight available to π outside P is the key. We classify the sixteen y rows of π with those eight coordinates deleted.

## Identity and symmetries

By (1) of the reduction and V=0, β=0, write

    λ=φ+η=L+Lᵣ+s,   D=A+P+K+φQ

with s constant and K quadratic or lower. Indeed D=A+C+Lλ+φQ+U+ηφ. In equation (2) of the reduction substitute U=B+qM+D. As at [weight 544](close544.md) this gives, modulo cubics,

    π′=π+P(D+P)=Γ(pol K)+(A+Q)K+φ(A+QK).                         (1)

For a direct verification we can first replace X by −X if necessary, adding T to F and preserving P,D,π, so φ has zero constant. The [checker](check_close548.py) tests K=0 on all 64·2·64 choices of r,s,φ. For general K the extra terms in the difference of the two formulas, modulo cubics, are

    (B+q+(1+q)M+U₀+P+A+Q+φQ)K

where U₀ is U at K=0. This follows from the divided square addition rule. The multiplier simplifies to λ. In (1) one may also replace φ by φ+1 and K by K+Q together, since Γ(pol Q) agrees with A modulo cubics.

Translate e so P consists of zero, the six unit vectors and 111111, denoted by I. We may now permute all eight members of I. Each permutation extends uniquely to an affine map by the circuit relation. It preserves pol L, since for any three distinct i,j,k in I the polar pairing of i+j and i+k is one, as checked on the unit basis and their sum. Permutations of the five coordinates of (y,parity y) preserve Q,A. Thus (1) is preserved modulo cubics, including the divided square by its exterior transformation rule. The final tests use the polar of L, with any affine addition allowed in the Fourier bounds.

Call the 56 points outside I ordinary. Denote the weight of π on I by t₀ and on ordinary points by t₁. The reduction gives

    t₁≤34,        3t₁+t₀≤114.

We use π′, which agrees with π on ordinary points. Express

    K(e,y)=g(e)+u(e)+m(y)·e+t(y)+a·y,
    φ(e)=p·e.

Here g,t are homogeneous quadratics in algebraic normal form, u is affine, and m(y)=Σ yᵢ mᵢ is an e covector linear in y. Identify covectors with their linear words, and polar forms with their squarefree quadratic parts. Write ∧ for the highest-degree exterior product.

## Low rows and their possible cubic parts

Let Oᵧ be the restriction of π′(·,y) to the 56 ordinary points. Its extension to the whole e space has fourth part Γ(g) by (1). The parity and six first moments of a word of degree at most four vanish. These seven constraints determine the missing eight values up to adding the indicator of I, which has nonzero fourth part. Consequently there is at most one extension for each prescribed fourth part. The sum over y of Oᵧ is g plus an affine word on the ordinary points by (1). Write μ for the minimum weight of this punctured coset.

The [enumerator](check_close548.cpp) forms orbits of all 32768 choices of g under adjacent transpositions of I. For each fourth part it makes a table of ordinary supports of size at most four, trying both completions given by the moments. Since t₁≤34, some row has weight at most two.

* If the minimum row weight is two, at most two weight-two patterns occur in the table and μ>10, as verified for every such orbit. There are at most two rows heavier than two, totaling at most six. Thus the weight of the sum is at most 4+6, impossible.
* For minimum zero or one, the lightest pattern E is unique. At minimum one, the checker finds μ≥16. At minimum zero, Γ(g) is either zero or the fourth part of I, so the table is extended to weight five for these two fourth parts.

A difference of rows with the same cubic part is quadratic or lower. If nonzero, its ordinary weight is at least eleven. Indeed the full minimum is sixteen and a four-flat contains at most five points of the circuit, while higher weights are at least 24. Likewise a nonzero cubic or lower word has ordinary weight at least four, by the minimum eight on a three-flat and the next weight twelve. These use the Reed–Muller minimum and gap.

By (1) the difference of cubic parts from E has form

    s(y)=s₀+g∧(m(y)+pQ(y)).

Each scalar coordinate combination belongs to the span of affine words and Q. Its nonzero minimum is six. If two such components are independent, their supports have union at least ten. Indeed twice the union size equals the sum of the weights of the two components and their sum, at least 6+6+8 since at least one of these three words is affine. In that case t₁≥40 if E is zero. If E has weight one every other row has weight at least three, so t₁≥16+2·10, again impossible. Thus s vanishes or takes a single nonzero value on a set H of six or eight y. Here sizes larger than eight are ruled out by the same estimates and the possible weights.

Suppose E has weight one and H is nonempty. Off H any change from E costs at least ten in place of one, exceeding the budget. On H let b be the minimum row weight in that cubic class. Then b is three or four, with four possible only for six rows. A different row there costs at least 11−b. Thus at most one row differs from the minimum pattern, and the weight of the sum of all rows is at most 2b+6≤14, contradicting μ≥16. Therefore H is empty.

Suppose E is zero and H is nonempty. The minimum b on H is at least four. A nonzero row off H would cost at least 11 in addition to 6·4, impossible. If |H|=8 then all eight rows must be the same since a change costs at least three extra. Their sum vanishes, impossible since g≠0. Thus |H|=6 and b is four or five. Relative to the unique lightest pattern E′ for this cubic class, at most four rows differ, by

    6b+(11−2b)·number of changes ≤ 34.

These changed positions are affinely independent, since H is a weight-six translate of the complement of Q and is an affine circuit. The checker tries each nonzero value in the image of g∧, each weight-six H given by Q plus an affine term, up to the five-coordinate symmetry, and all lifts of the coefficients to p and mᵢ through the kernel of g∧.

Finally, when H is empty, at most three rows differ from E. Indeed a change costs at least 11 if E is zero and at least ten otherwise. The changed positions are again affinely independent. For g≠0 the checker takes p,mᵢ in the kernel of g∧. The g=0 case is reduced below.

## Recovering the rows

Let Rᵧ be the quadratic part in e of the completed row of π′. Directly from (1),

    Σ_y Rᵧ=g,          Σ_y yᵢRᵧ=p∧Σ_{j≠i} mⱼ.                       (2)

The first equation takes the full y coefficient, the second the coefficients containing all y bits except possibly i. The term A vanishes after multiplication by yᵢ. The baseline rows E or E′ on the two groups contribute zero to these five sums since the groups have indicators of degree at most two on four bits. The nonzero deviations of R from the baseline occur at a subset of the affinely independent changed positions. For each proposed set of at most three positions, or at most four within H when H is nonempty, the checker solves (2) uniquely by affine interpolation on that set and checks consistency. This includes cases where only an affine part changes at additional positions.

For i≠j the yᵢyⱼ coefficient in R is

    mᵢ∧mⱼ + p∧u₁ + (gp)₂ + tᵢⱼ g.                                (3)

Here u₁ is the linear part of u and (gp)₂ takes the actual degree-two coefficients of the Boolean product. Indeed Γ(pol K) supplies the first and last terms. The quadratic coefficients of A and Q cancel in their sum, and each yₖQ has zero quadratic part.

If g=0, E is zero and every Rᵧ is a combination of the right sides of (2), hence a multiple of p in the exterior algebra. Equation (3) gives mᵢ∧mⱼ=0 after quotient by p. Thus m(y)=v h(y)+p d(y) for some e covector v and linear forms h,d. This includes p=0. The possible p masks under permutations of I and constant normalization are 0,1,7 according to the smaller weight of p or its complement on I, namely 0,2,4. Here the permutation group is the full symmetric group on the eight points. The enumerator tries v modulo p and every h,d, omitting unused terms. It identifies pairs by the four joint counts of (v,p) on I up to complementing either bit. These counts characterize the action on linear parts since equality on I determines an affine word. Similarly the five-coordinate coefficient vectors of (h,d) are determined up to permutation by their four joint counts, with either vector replaceable by its complement on the even five-space. This leaves 99 choices.

After (2), try all affine additions to each baseline row with its prescribed change of quadratic part. Retain ordinary weights totaling at most 34. For each of 64 choices of t, determine u uniquely from the sum of these rows. With τ=Σ_y Q(y)t(y), that sum equals

    g+u+p+(1+p)τ+Γ(t)₁₂₃₄

on the ordinary points. Check (3), then try all sixteen slopes a. Compute the right side of (1). Subtract it on the ordinary points and take the y algebraic normal form. For each y monomial of degree j the residual coefficient must extend to an e word of degree at most 3−j. Use the same moment completion as before, this time requiring vanishing fourth part, and check the degree. The extension is unique. Recover π by adding P(D+P) and impose 3t₁+t₀≤114. This gives **76,806 records**, counting repetitions, in 89 classes by the eight counts of (D,π,P).

## Final tests

Apply the [final Fourier and sparse-lift arguments at 544](close544.md), with γ=(−1)^Q on four bits, the six-bit polar of L on the sum channel, and the local rows of [the present reduction](check_bal548.py) with V=0. Impose all eight class counts of each record. The permutations used here preserve pol L, so a single sum-channel sign (−1)^L suffices. In particular for integer masks α,β constant on the eight classes and θ≥0 use

    Σ (αu′+βv′+θc) ≤ Σ max(|hat(γα)|,32θ) + Σ |hat((−1)^L β)|,

where u′,v′ are the two X words modulated by (−1)^M as in that argument. Of the records, 38,782 fail ordinary integer comparisons and 37,991 more fail with this transform test, using the [provided certificates](close548.json).

For the remaining 33, the centered lift X* from that argument has half-integral normalized coefficients with absolute sum strictly below nine, checked on each record. Here Z* has absolute sum seven. Both lifts have magnitude at most eight at each point. As in the cited proof, the number of zero differences from the lifts over the two words is strictly below 64. Yet the zero differences on X form a nonempty word of degree at most five on eleven bits, of minimum weight 64. This excludes the remaining records.

Run check_bal548.py, compile check_close548.cpp with GNU C++17 and optimization, and give the executable a temporary output filename. Pass that filename to check_close548.py, keeping the two JSON files and the earlier Python checkers alongside the scripts. All certificate verification is integral.
