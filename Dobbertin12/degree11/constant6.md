# Constant internal matrices in balanced rank six

Use the [normalization](allranks.md). Assume T=z+x₁x₂+x₃x₄+x₅x₆. Write a=(x,z) for the seven index bits and w for four internal bits. The index sets A₀,A₁ defined by T=0,1 each have size 64. Suppose that the common cubic on w is zero, that the alternating matrices B_J,B_F on w are constant and that **J depends on w**. We exclude this case.

Write L,M for the linear coefficient vectors in w of J,F. They have degree at most two in a and differ by affine terms. Normalize the weights of J and (1+T)F by dividing by 32, giving j,f. Thus a full index cell counts as 1/2. In the unshifted Parseval bound, after the origin, one has

    (7/4)(j+f) + 1/8 + extra ≤ 41.                                  (1)

For an active cell (a in A₁), put P=(X−2(−1)^F)/8 modulo two. Where J=0 put R=(Z−r)/8 modulo two. Each P=1 costs 224/2048 extra and each R=1 costs 192/2048. Indeed Y=(−1)^F X takes values −14,−6,2,10,18 there, and 324−X²≥4(18−Y)+192P. The two parity charges refer to distinct summands and may both be used.

## Frequency estimates

In n active cells with the same internal Fourier label ξ, suppose the normalized Fourier coefficient of the sign of F at ξ has magnitude b on every cell. An extra charge in (1) is

    max(0,18bn−64β(n))/32                         if ξ≠0,
    max(0,18bn−32β(n)−n)/32                      if ξ=0,          (2)

where β(n)=k+(n−k²)/(2k+2) with k the largest nonnegative integer of parity n below or equal to √n. These estimates may be added over disjoint groups of cells in place of their P charges. Use the zero-label estimate once on the union of all selected zero-label cells.

Indeed the sum of 18−Y, averaging in w and summing over the group, is at least 18bn minus the sum of the magnitudes of the normalized internal X coefficients at ξ. This latter sum is bounded by summing half the absolute signed index character sums over 128 frequencies. The mean absolute sum is at most β(n) by the second moment n and the inequality (|s|−k)(|s|−k−2)≥0. The same second moment applies with the z frequency fixed since the active indices form a graph over x. When ξ=0, on the 64 frequencies with z frequency one, a nonzero coefficient of X forces the matching Z coefficient to vanish. This saves 1/8 per frequency in the 2ρ≤8 bound, since the transform of r there has magnitude 1/8. In the numerator of (2) each such frequency contributes at most (|s|−8)₊/2 ≤ s²/64. This gives n after summing. This proves (2).

We also use the shifted estimate

    (7/4)(j+f)+1/8 ≤ 5+2√(64m)                                   (3)

when the sign of F on the active cells uses at most m internal Fourier labels. This is the [usual shifted energy calculation](weight768.md), using Parseval and Cauchy on 128m frequencies. When F is affine in w with at most three nonzero labels besides zero, (2) bounds the right side further by

    5 + 2√(3(64−n)) + √n + n/32 ≤ 7+8√13,

where n is the active count at label zero. Apply (2) without taking positive parts and use Cauchy twice.

## Index weights

For a scalar polynomial Q of degree at most two on the indices, its counts on A₀,A₁ are

    (128−B−C)/4, (128−B+C)/4,

where B,C are the Walsh sums at zero of Q and Q+T. For polar half-ranks i,u, they have magnitudes zero or 128/2^i, 128/2^u. One has i+u≥3. If equality holds they cannot both be nonzero. Indeed the two polar images then sum directly to the image of the polar map of T. Their common radical contains the z direction. For both Walsh sums to be nonzero both polynomials must be invariant in that direction, contrary to T. A nonzero affine has at least 28 ones on A₀. A quadratic other than 0,T has at least 12 there. The same applies on A₁ with exceptions 0,1+T. These assertions follow by the displayed formula.

Whenever B_J=0 write r₁ for the dimension of the space of common quadratic parts of the components of L,M. Then j is a multiple of 1/4 since each affine cell has weight zero, half or full. For r₁≤2, as needed below for the affine-half comparisons, take r₁ quadratic components and the other 4−r₁ affine components as coordinates of L. Then the indicator of L≠0 has degree at most 4+r₁≤6 and hence even weight, so j is a multiple of 1/2. The following lower bounds on j hold.

| r₁ | 0 | 1 | 2 | 3 | 4 |
|---:|---:|---:|---:|---:|---:|
| j | 16 | 11 | 14 | 15 | 16 |

A nonzero affine component of L costs 16. Every nonzero quadratic component has weight at least 32, with the next possible weight 48. On L≠0 the cell weight is half. For one minimum component its support is an affine five-flat. Every fixed w section has at least six ones outside it. This follows from the [six-bit support argument](radical6.md) on each z slice if both slices are met, and the empty slice alone contributes eight otherwise. This proves the bound 11. In general sum the weights of the 2^r₁−1 nonzero combinations of independent components and divide by 2^(r₁+1) to bound j. One component of weight at least 48 suffices for r₁=2,3. For r₁=4, a rank-four or larger component forces at least four such components by the quadratic minimum on a nonzero four-row Pfaffian. If all polar ranks are two but a weight differs from 32, one component weighs at least 64. These give 16 or more.

When all combinations weigh 32 their rank-two forms share a common factor or are supported on a three-space, by the [intersecting forms argument](const.md). In the first case the five-flats lie in the same affine hyperplane since any two overlap. At least four further ones per fixed w occur outside by the six-bit support argument. This adds two to the normalized count. In the second case with no common factor one must have r₁=3. In the quotient three-space each support consists of two points, since the affine terms must lie in the corresponding polar image to give weight 32. Summing the seven weights and dividing by four would give a nonintegral union size, impossible.

## Both matrices zero

Let h be the dimension of the value span of M and put r₁=r' in what follows. Then r'≤h. The h=0 case fails by (2) with n=64 and b=1. If a scalar combination of M equals T, the number of active labels is at most 2^(h−1). Also j≥20−12/2^r'. Indeed the component of L paired with T has weight at least 56. Pair the remaining nonzero quadratic parts by adding the polar form of T. Each pair has weight sum at least 32+48 since its two ranks sum to at least six. This gives the bound for j. For h≤2, (3) with this bound and f≥0 suffices when h=1 or r'=2. For r'=1,h=2 the independent affine component adds f≥7. For h≥3, h>r' also gives f≥7. In fact h−r' independent affine components give the successive bounds 7,11,13,14 for dimensions 1,2,3,4. Their common zero set is empty or a flat meeting A₀ in at most 32/2^(h−r'−1)+4 points by the Walsh bound for T, since at most half the characters have z frequency one. If h=r', summing the 2^h−2 other component counts gives f≥12(2^h−2)/2^(h+1). Substitution in (1),(3) excludes every case with T a component.

Suppose no component equals T. The [finite check](check_constant6.py) now leaves only (h,r') equal to (2,1),(3,1),(3,2). Here is its full rule. Choose h independent components of M, with matching components of L. For each of the 2^h−1 combinations use a triple (l,x,y) bounding the L weight below and recording the M counts on A₀,A₁. There are 2^(h−r')−1 affine combinations, with l=0 allowed. For the others l≥(128−128/2^i)/2. Generate x,y by the preceding Walsh formula. Keep only triples undominated for smaller l,x and larger y, also when adding triples. For their sum (l,x,y) the bounds are

    j≥l/2^(h+1), f≥x/2^(h+1), n≥64−2y/2^h,

with n the active zero-label count. Apply also the bounds already given, rounding both j and f up to quarter units. The remaining 64−n active points use at most 2^h−1 nonzero labels. The check minimizes the sum of (2) over all distributions by adjoining one label at a time. All computations use rational arithmetic.

For (3,1), j≥11,f≥11 and j≤12. Thus for two independent affine components of M, the corresponding L components must vanish, since a nonzero affine would give j≥16. Neither affine combination can be constant one, which would force f=16. On their two internal bits the coefficient of the product in P is Y+M₁M₂ up to an affine term, and in R it is Y, for a common quadratic or lower Y in the remaining coordinates. Indeed the corresponding integer coefficients of X,Z are multiples of eight (by the w-affine restrictions), agree modulo sixteen in orders four and higher and vanish there modulo sixteen above degree four. For orders two and three the coefficients can differ after division by eight by an affine term. The product term comes from lifting the affine F sign. If Y is nonzero then R costs at least 192(16−j)/(4·64)≥3 since J is independent of those two bits. If Y=0, the product with any affine correction has at least 12 active indices at each fixed remaining internal coordinate. Thus P costs at least 224·6/(4·64). Either contradicts (1).

For the two remaining pairs take the nonzero affine component λ of M. It is nonconstant since f<16. On λ=0 let a be the number of active indices, u the number of inactive indices with M nonzero, and t the number of active indices with M zero. The other half has a inactive indices. Therefore f≥(a+u)/4. Apply (2) separately on each half, using at most 2^r'−1 nonzero labels on λ=0 and 2^r' on λ=1. The second part of the check tests these bounds. It gives a=28,32,36, with the following limits.

* For r'=1 one has j≤12. For a=28, u≤4 and t≤19. For a=32, u=0 and t≤16. The value a=36 fails.
* For r'=2 one has j≤16. For a=28, u≤9 and t≤14, with t≤7 if u≥6. For a=32, u≤5 and t≤10. For a=36, u≤1 and t≤4.

For r'=1 the nonaffine component has rank two when j<12, and at most four otherwise. For r'=2 no combination can have rank six since then j≥17 by the pairing argument above. Hence on λ=0 all component ranks are at most four. T there has rank six with sign sum 8 or −8 for a=28 or 36, and rank four with sum zero for a=32.

On the six-bit half, the two counts for a component are (64±(64−2a)−B∓C)/4, now for six-bit Walsh sums. For a=28 every nonzero component has at least six inactive ones. With at most nine inactive ones it has at most eighteen active ones. Both follow by substitution for ranks up to four, noting a nonconstant affine has at least sixteen inactive ones. Thus u=0 forces t=28. With u≤9 at most two independent components occur. If two occur, summing their three inactive counts gives u≥9, with equality requiring each count six. At count six the rank-four possibility has 18 active ones, so one needs the following additional detail. Equality u=9 in (1) forces j=14. Thus for two independent components at least two of the three have rank two or less, since two ranks four would force j≥16. Each of the two rank-two components then has ten active ones. Their total with the third is at most 38, hence t≥28−19=9. With just one independent component t≥10. This excludes a=28.

For a=36 the minimum nonzero inactive count is two by the same formula, impossible. For a=32 the minimum is four except for T itself, which vanishes on the inactive set. A nonzero combination equal to T on this half must have rank four. With r'=1 it cannot occur since j=11 at a=32. With r'=2 it forces the active labels on this half to lie in a nonzero coset of size two. Their charge by (2) is at least (18·32−64√64)/32=2. This exceeds the allowance if u≥4. If u<4 all other components there must be zero or T, giving a single label on all 32 and an even larger charge. Without T, u≤5 implies at most one independent nonzero component there since three nonzero counts of four would give u≥6. A single component with at most five inactive ones has at most twenty active ones by the same Walsh formula. Thus t≥12, excluding r'=2, and u=0 gives t=32 for r'=1. This completes the zero-matrix proof.

## Positive rank for J

Rank four costs 24 before F, impossible. Rank two costs 16, excluding a simultaneous rank-two or larger F. Assume then B_F=0 and write h for the value span dimension of M as before. For h≤1, (3) contradicts j≥16. When h=2 the presence of T as a component again gives at most two labels. Otherwise f≥3·12/8 and the refinement of (3) with three nonzero labels is insufficient.

Suppose h≥3. Then f≥4.5 by summing the nonzero component counts and allowing one T. Choose w coordinates with the paired term of J equal to w₁w₂. An L component outside the pair, if nonzero, adds at least 32/8=4 to j by raising corresponding cell weights to half. Hence all such components vanish. At least one component λ of M outside the pair is nonzero, thus affine. Its inactive count must be 28 since f<7.36. On λ=0 the other components must vanish on A₀ since at most one extra inactive cell could be nonzero. Indeed T on this half has rank six with positive sign sum, and any quadratic other than 0,T has at least six inactive ones there by the count formula above (rank six itself has |B|≤8, and |C|≤32 unless Q+T is constant). All 28 active cells on this half therefore share a label. Even (18·28−64√28)/32 exceeds the remaining allowance in (1).

## Positive rank for F with zero J matrix

If B_F has rank four then f≥12, j≥11. On every active cell the quartic part of P on w is the common quartic coefficient of X/8 plus one from lifting the two pairs of F. On a cell with J identically zero the quartic part of R is that same coefficient of X/8, by divisibility of the order-four coefficients of X+Z by sixteen. Thus either all 64 active cells or at least 128−4j cells on the J side each cost at least one parity point. This exceeds the remaining allowance.

Let the paired term of F be w₁w₂. Write M* for the last two components of M. Thus f≥8 plus 1/8 per inactive index with M* nonzero. If M*=0 then apply (2) with ξ=0, b=1/2, n=64. The extra charge is eight, contradicting j+f≥19. If the common quartic coefficient in X/8 and Z/8 on w is nonzero, P on all active cells and R on the at least 128−4j zero J cells each have at least one point, again impossible by (1).

So the parity functions in w have degree at most three on their respective full cells. The cubic coefficients are as follows, with E the embedding of a two-vector in the coefficients of w₁w₂w₃ and w₁w₂w₄.

    R on a zero J cell      Y(a)
    P on an active cell     Y(a)+c+E M*(a)

Here Y is affine and c is constant. Indeed the pure internal cubic coefficients of X,Z are divisible by eight by their degree-two bits modulo eight. Dividing by eight, reducing modulo two and using the higher integer divisibilities gives the claimed affine maps with identical linear part. In the lift of F only products of the pair with a disjoint linear term contribute cubic coefficients.

For the rest of this section count (1) in j+f units, so the bound is 327/14 < 23.36 after the origin. Each nonzero P cubic adds at least 1/8 per active index and each nonzero R cubic adds at least 3/28 per zero J cell, by minimum distance.

If Y is nonconstant it contributes at least (3/28)(64−4j) from R. Without the M* costs this already gives at least j+8+(3/28)(64−4j)≥21.14. If a nonzero component of M* is affine it adds at least 28/8. For a component of rank two or four, count at least 12 inactive and 12 active contributions, the latter from that component plus the relevant affine correction. This adds at least three. If the component has rank six then j≥14, giving at least 22.85 before its own charges. Unless the component is T it adds at least 12/8. If it is T, then M* and this cubic correction on that component may cancel on A₁. For this to save the active 12/8, the corresponding coordinate of Y+c must be constant one. Any varying component of Y outside the image of E then costs at least 28/8 on A₁. If variation is within the image of E, the second M* component either pays as above, or is 0,T, and the corresponding varying correction costs at least 28/8. When Y is constant nonzero the R charge alone gives j+8+(3/28)(128−4j)>23.36.

Finally let Y=0. If c lies outside the image of E, all active cells pay, impossible. Write c=E d. Then

    j+f+extra in these units ≥ j+8+wt(M*+dT)/8.

A zero map M*+dT with M* nonzero forces j≥14 and a single M* label on A₁, so (3) with m=4 fails. Otherwise its weight is at least 32, forcing j=11 and weight exactly 32 since the next possible scalar weight is 48 and two independent components have union at least 48. No component of M can have rank four or six for j=11, so d=0. Indeed adding T to any rank-two form has rank at least four. At least 44 active cells then have M*=0 since a weight-32 scalar has at least 12 inactive positions. On them apply (2) with b=1/2 and ξ=0. This is disjoint from the active P costs already used. The resulting addition of at least (8·44−32√44)/32 in the original units exceeds the allowance. This proves the constant-matrix case.
