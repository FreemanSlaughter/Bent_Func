# Completing the six-label case at u=448

The [polar reduction](polar640.md) leaves the case where D and H are affine in y on every label. We now exclude this case as well. Use the notation there, in particular

    M=1+L,    q=Q+M,   K=F₀+M+D+LQ,   E=7(k+p)+6(d−i),
    E+6W+(Δ−1536)/32 ≤ 868,    E+6 wt V ≤ 1480,    Δ≥1536.

Write μ=μ(g). The words counted in k+p have the same polar g after removing A on Q=0, so μ can only be 1,5 or 7.

## The higher minima

Let h count nonzero D sections on the six circuit labels and t count nonconstant ones there. Then d=32(2h−t) and E≥6d+(112−6h)μ. For μ≥5 this leaves h=0 or h=t=1. In the latter case some H slope outside the circuit is nonzero. Indeed if they all vanished, each slope coefficient of H, being quadratic in e, would be zero or L. As the D and H slopes differ by an affine map, the D slopes on the circuit would have zero sum. Thus W≥26 since a nonconstant affine bit in y has at most six of its 32 ones on A. But 192+106·5+6·26>868.

Hence h=0 and W≤51. At most one nonzero H slope outside the circuit is possible. The H slope has even sum there by degree and its sum on the circuit is zero because the D slope vanishes there. Thus H has no slope outside the circuit. Its slope map is a constant vector times L. A nonzero such vector would give wt V≥wt H≥192, impossible by E≥560 and the second inequality. The D slope is then affine and vanishes everywhere since the circuit spans.

Consequently the corrections to A+g counted over the sixteen labels have an affine slope map, from K. The [checker](check_affine640.cpp) verifies a unique optimum, with cost increase at least six or two for any slope change when μ is five or seven respectively. A nonzero discrepancy would occur at least eight times, exceeding 868 in either case. Constants in K+A+g have even sum by degree at most three. Thus a complement would occur at least twice, also impossible.

For all 112 and 980 polars respectively the checker calculates Δ using the sign of A+g on the circuit times the indicator of Q=1. The common affine correction has no effect. The [odd test](switch532.md) uses signs of A+g on the ten other labels at Q=0 up to a character and 32 choices of label signs modulo characters. Use local coefficient 36 and subtract 32p=320μ from the raw test to cover the K contribution. For every record the resulting charge together with 224·16μ and Δ exceeds 29312.

## The two lifts at minimum one

As in the [ten-label proof](m384.md), replace X by −X if needed to take g=0. Write T=F₀+B, a quadratic or lower word on the core. Thus F+J=T+z. Write λ for the slope of T in y, an affine map of e, and η for the slope of K+A in y. It differs from λ by the slope of D, and is quadratic or lower in e. A nonzero counted slope costs at least 15 instead of one. A zero slope with flipped constant costs 35.

Use integer words S=L−2δ, m=2⌈wt y/2⌉−3 and σ=(−1)^z. Put

    Z*=−m+2σS,         X*=−1−Z*+2(−1)^(T+z),
    V=(Z−Z*)/8,        Y=(X−X*)/8        modulo two.

The lifts agree modulo eight since X+Z≡1+4(F+J). The correction words are quartic or lower. Indeed the integer lift of 4(T+z mod 2) has all coefficients of orders five and higher divisible by sixteen since any such term uses at least three monomials in the XOR expansion. Also

    Δ_z Y=K+A,       Δ_z V=H,       Y+V=Γ(pol T) modulo cubics.

For the first identity the z difference of X* gives D*=T+M+δ by substitution. The last identity uses divisibility at orders four and higher for X+Z and the fourth part in the lift of 4(T+z), namely eight times the divided square.

Let a count the circuit labels with λ nonzero, b the outside labels with η nonzero, and r the circuit labels where the counted slope is zero but the constant is flipped, so kₑ=35. On the circuit X*=m−1 unless T+δ=1, when it is m−1±4. Elsewhere it is m−1±2. Thus |X*|≤8, |Z*|≤5. Differences from the lifts have magnitude at most 24. For magnitude 24 to occur requires |X*|≥6. Outside the circuit this can occur at just one z for y=0 on each label. On the circuit it requires T+δ=1 and y=0 or Q=1, again at one z. A nonconstant affine bit has at most sixteen ones on Q=1 by the quadratic spectrum. Consequently the number N of differences of magnitude 24 satisfies

    N ≤ 10+29r+17a.

For normalized lift coefficients s,t on the same frequency, disjointness gives

    mean ((X−X*)²+(Z−Z*)²) ≥ 512−G,
    G=Σ (max(|s|,|t|)−s²−t²).

The even frequencies contribute zero since the eight nonzero coefficients of each lift there are half units on the same support. In the odd channel s=−t+u where t is zero or ±1/2 and u is the coefficient of twice the sign of T. A frequency with u=0 contributes zero. If the polar rank of T is j, the sign has support size 2ʲ and |u|=2^(1−j/2) there. Each contribution is at most 1/4, or at most 3/16 for j=6 and 7/64 for j=8 by substitution. Thus G≤4,12,28 at ranks at most four, six and eight respectively. The rank is at most four plus the dimension of the linear part of λ since T has no pure y quadratic. The six circuit slope values sum to zero and determine λ, giving

    G ≤ 4 for a≤2,    G ≤ 12 for 3≤a≤4,    G ≤ 28 otherwise.

Indeed for a positive a at most four their span has dimension at most a−1 and the polar rank is even.

Let Z₀₀ count zero differences across both 2048-point words. Relative to 256 per squared difference, an odd multiple of eight costs 192 with a correction of 512 at magnitude 24. Hence

    192(wt Y+wt V)+256Z₀₀ ≤ 2048G+512N.                       (1)

## Forcing K=A

As before let h count nonzero D sections on the circuit, t count nonconstant ones. We have h≤4 since E≥112+186h. Each circuit slope change costs at least 98 extra except on an affected D section where it costs at least fourteen extra after charging 6dₑ+kₑ. Thus E≥112+98(a+b)+102t. In particular a+b+t<8.

Suppose K≠A. If H=0 then η is affine and its support has size at most a+b+t, forcing η=0. Thus K+A is a nonzero quadratic or lower word in e alone. On at least four labels it is one. Each such label raises E by at least 186 above the seven-unit baseline, either by a nonzero D section on the circuit or by a complement costing 238 extra. In fact some label must cost the latter unless h≥4. At h=4 we already have E≥856, and all four exceptional labels would have to be nonconstant D sections. Since η=0 all four λ values there are nonzero, giving E≥112+4·200>868. With h≤3 the bound 112+3·186+238 also suffices. Thus H is nonzero. We have wt V≥128 and wt Y≥128 by the two nonzero differences.

We can assume E≤604. Indeed if E>604 the second budget forces V to have weight 128, so V is an affine 7-flat. Its projection H on the core is injective after forgetting z, with z an affine bit on that projection. Because H is affine in y, the nonempty sections of H are either two full labels or four parallel five-flats, indexed by an affine plane in e. A full circuit label costs at least 22 in W by the distance of A+Q to affine words, as checked in the [balanced proof](close544.md). A full outside label costs 56. In the five-flat case at least one of the four labels lies outside the circuit and costs at least 26. Each circuit label costs at least six since Q restricted to a hyperplane has rank four, hence distance twelve to affine words, and the hyperplane meets A in at most six points. Either way W≥44 and E≤604.

A finer lower bound is

    E₀=112+192(2h−t)−6h+98(a+b)+238r
        −204 min(h−t,r)−114 min(t,max(0,r−h+t))−84 min(a,max(0,h−r)).

This assigns the most favorable possible overlaps on the h affected labels. For a complement the 238-unit increase can be reduced by 204 on a constant D section, or by 114 on a nonconstant one since at most twenty points of Q=0 lie on a hyperplane. Indeed then 7·35−6·20−1=124 extra remain. For a nonzero slope the possible reduction is 84, so it is optimal in this lower bound to give overlap priority to complements.

The checker takes h=0,…,4, t=0,…,h, a=0,…,6, b=0,…,10 and r=0,…,6−a. It applies E₀≤604 and 192·256≤2048G+512(10+29r+17a) with the upper bounds above, using the following restrictions.

* The sum of λ on the circuit is zero, so a≠1. If t=0 then η agrees there with λ and has zero sum elsewhere by degree, so b≠1.
* If a=0 then η has t nonzero circuit values. A nonzero component of η has weight at least four by the quadratic minimum, so either t=b=0 or t+b≥4.
* If b=0 then η is a constant vector times L by the [four-bit calculation](switch544.md). Thus a≤t or 6−a≤t.

Only (h,t,a,b,r)=(0,0,3,2,0) remains, with E≥602. Again V is an affine 7-flat, and W≤44. If H uses two whole labels its slope vanishes, forcing η affine, impossible with support size five. Thus H uses four five-flats. Exactly one lies outside the circuit. On the other three its slope is the same nonzero vector, contradicting zero sum of the H slopes on the circuit since D vanishes there and the slopes differ by an affine map. This proves K=A.

## The last four possibilities

Now H is quadratic or lower, hence zero since wt V<256. Also D=T+M+δ. On the circuit F₀=A+Q+D, so a=t and r=h−t. The bounds become

    E ≥ 112+200t+412r.

Indeed a nonzero slope pays at least 192+15 instead of seven, and a constant one pays 384+35 instead of seven. As a≠1 the possibilities are t=r=0, r=1 alone, t=2 alone, or t=3 alone.

At t=3 permute the three affected labels to 0,7,11 in binary integer notation. Their slopes are u,v,u+v. Permuting the seven coordinate forms allows u to be 1,3 or 7 as a binary mask, and we take all 62 remaining nonzero choices of v. The checker extends the slope map affinely, tries all eight choices of constants on the three affected labels and evaluates E and Δ exactly. On the ten other labels F₀=A+1+D, so the odd signs use the same affine slope map and label constants. The parity of those constants equals one plus the sum of the three affected constants since D+δ is quadratic. Use all sixteen such patterns modulo affine signs. The odd test on Q=0 uses coefficient 36−8A. All 23808 comparisons exceed the budget.

For the other possibilities G≤4 and N≤44. If Y is zero, N=0 so V=0 by (1). If Y is nonzero, (1) and the quartic weight gap give wt Y=128, V=0. Then Y ignores z and indicates an affine six-flat on the core. Also (1) requires N≥32. For t=r=0 this is already impossible. For r=1 the special circuit label contributes at most 29 and must be the entire projection in e to reach that bound. If the projection uses more labels, the fiber there has dimension at most five and contributes at most 21 by the quadratic hyperplane bound and y=0. Thus even with ten outside positions N≤31.

### Two equal slopes

At t=2 the two affected circuit labels have equal slope. For N≥32 the projection of the six-flat must consist exactly of these two labels. Indeed a one-point projection gives N≤17. With two labels and only one affected the upper bound is eighteen. With four labels each four-flat fiber meets Q=1 at most twelve times by polar rank at least two on the fiber, so the bound is at most 2·13+2. With eight or sixteen labels the affected fibers have size at most eight or four, with at most ten other contributions. Thus we have two five-flat fibers and N≤34. Both fibers coincide with the corresponding hyperplanes D=1. Otherwise an intersection is empty or a four-flat, contributing at most thirteen, so N≤30.

Here the polar rank of T is exactly four. Indeed Y has fourth part Γ(pol T), which is nonzero, and the rank is at most four. The direction of its six-flat is the radical of pol T. This follows in paired coordinates where the divided square is the product of the four independent normal forms.

On the six-flat Y the labels are on L=1 and D=1, so (−1)^T=−S there. Replace the first lift by

    X′ = X*−8σ(−1)^T Y.

This makes X≡X′ modulo sixteen since Y was precisely the parity of the quotient by eight. It replaces m−1−4σS by m−1+4σS on the flat, so |X′|≤8. Also Z≡Z* modulo sixteen since V=0.

The normalized transforms on the ten core bits of 2(−1)^T and 8(−1)^T Y have the same support, with all nonzero magnitudes one half. For the former this is the quadratic spectrum at rank four. Its support is the set of characters agreeing with the constant sign derivatives on the radical. For the latter, the six-flat is parallel to that radical, so restriction of the sign is a character up to an overall sign on the flat, with exactly those derivatives. The normalized magnitude is 8·64/1024=1/2. Consequently

    X′+Z* = −1+σ(2(−1)^T−8(−1)^T Y)

has integral normalized Fourier coefficients. Both lifts have half-integral coefficients, so at any frequency the pair s,t is either integral or both are odd halves. In either case s²+t²≥max(|s|,|t|). The disjoint-spectrum bound with these lifts therefore gives a mean sum of squared differences at least 512. Each difference has magnitude at most sixteen by the congruences and size bounds. Thus equality would require magnitude sixteen everywhere, impossible at a zero of X because |X′|≤8.

### Both corrections zero

It remains to exclude Y=V=0. The differences are multiples of sixteen of magnitude below 32. By (1) at most 32 are zero. Since the polar rank of T is at most four, both lifts have half-integral normalized Fourier coefficients. Thus 1+(X−X*)/16 modulo two indicates zero differences on the X side, has degree at most five and is nonzero at a zero of X. Its weight is at least 64, a contradiction.

This completes the exclusion. Compile check_affine640.cpp with GNU C++17 and optimization alongside channel532.hpp.
