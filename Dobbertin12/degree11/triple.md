# A single internal triple in rank four, weight 1280

Use the notation of [the seven-variable reduction](elliptic4.md). Suppose H=abc. Write v=(a,b,c) and denote the other four internal coordinates by u. We prove the following restrictions.

* The weight w of J is at least 416.
* If the map of quadratic classes of J is constant, it is zero. After normalizing internal translations, J must then have a nonzero vector of internal linear coefficients.

The second statement excludes, in particular, J equal to one triple indicator plus an arbitrary function of the index, even after an index-dependent affine translation. The check in [check_triple.py](check_triple.py) verifies the small tables below.

## Coordinates and costs

Remove the pure v quadratic terms in J,F by internal translations affine in the index, with the two translations differing by a constant. As in [the two-triple argument](elliptic_pair.md), the remaining quadratic classes q are affine with common linear part, the linear coefficients L have degree at most two and differ by an affine function, and the two constant terms have odd weight. We may use either abc or the zero indicator δ(v) as the triple, since they are translates. The six inactive indices are a cap in four bits. Their fifteen differences are distinct, since a nonzero derivative of the nonsingular T is balanced so exactly two inactive indices remain inactive under any nonzero shift. In particular any five span the whole space.

For a constant class complete the g nonsingular pairs of the pure u form, use bases on the radical and on v for the r remaining mixed products, and absorb the pure v quadratic terms by translation. Representatives up to affine terms are

    abc + ∑ᵢ₌₁ʳ vᵢ uᵢ + ∑ of g disjoint pairs on the last 2g u variables.

Here r≤min(3,4−2g). This normalization of F can be applied with the same linear substitution on J, preserving the triple-indicator case. The least weight m over affine corrections is 16,32,48,56 for g=0 and r=0,1,2,3 respectively, 40,48,56 for g=1 and r=0,1,2, and 52 for g=2. The check uses all 128 internal Walsh coefficients. At (g,r)=(0,1) the two minimizing linear parts form a line. In the displayed coordinates they are 0 and v₁, each requiring constant zero.

Use units of 16, so [the peak bound](elliptic_pair.md) allows at most 5808 after the origin. J and inactive F points cost seven each. An active cell costs at least max(14p,12p+320−9m), with p the weight of its next parity P. At internal frequency zero we may replace 320−9m by 544−9b, where b is the weight minimized over the constant at the actual linear coefficient. In a group of t active cells having a common peak frequency, another lower bound is

    12∑p + 9(64−m)t − min(256√t, c(t)),

where c(2)=256, c(3)=384 and c(t)=256t otherwise. These bounds are applied group by group, with the zero-frequency charge applied in aggregate on the groups where selected. The available budget already accounts for the extra cost of selecting internal zero frequencies.

## Constant nonzero J class

If the J class is constant, so is the F class. Without any parity charge the least possible F cost is 1664, attained as a lower bound only for (g,r)=(0,1), by six minimum weights and ten peak charges of 32. At every other type the lower bound exceeds 1776. Thus no J class with minimum at least 40 is possible.

In the minimum-32 class w≥576. Indeed a departure of L from the minimizing line occurs at least four times by the quadratic minimum weight, adding at least 16 each time. Otherwise the odd constant term forces at least one flip of cost 64. Thus F has at most 1776 and must also have minimum 32. The spare 112 allows at most one of the six inactive F linear parts to miss its minimizing line. Also w≤592. The projection of the J linear part off its minimizing line is therefore supported on at most five points. If nonzero it is constant off zero on a plane, since any nonzero component is quadratic of weight four and two different such supports have union at least six. Consequently the J linear parts lie in an affine space of dimension at most two.

The minimizing line of F and this space have directions spanning dimension at most three. Modulo those directions the F linear part is affine, and constant on at least five inactive indices, hence constant everywhere. The active peaks can therefore be chosen among at most eight frequencies. Two coincide and add at least 256 over their individual charges, an impossibility.

## A penalty for a triple indicator plus an index function

Suppose J=δ(v)+C(x) after the translations. Let R=(Z−(−1)^T−4J)/8 modulo two. For each fixed (x,u) the parity of ∑ᵥ R equals an affine function of (x,u) plus C(x). Indeed the integer sum of Z over the triple has its coefficients of orders at least two divisible by 16, by the integer Walsh expansion. The sum of J over v is 1+6C(x), and the sign (−1)^T contributes a constant modulo two. The affine part thus exists on the whole domain. Let γ be its sign.

When C=0, on the point v=0 the sign of R agrees with γ unless at least one of the other seven points has R=1. Also Z−(−1)^T on that point is −12 times the sign of R, or 4 times that sign. Write B for the number of R ones where J=0, and A for the number of points with J=1 and absolute shifted value four. The extra odd cost beyond 7w is at least 12B+8A.

Suppose C has weight one. There are 240 pairs (x,u) with C=0. On v=0 the absolute sum of γ times Z−(−1)^T is at most 256(4+1/4), by the normalized Fourier bound 1/2 for Z and the rank-four spectrum of (−1)^T. The other sixteen pairs contribute at most 16 each. Therefore

    12·240 − 24B − 16A − 16·16 ≤ 256(4+1/4),

and the extra odd cost is at least 768. The budget left for F is at most 5808−7·352−768=2576. If C has weight at least three then w≥544 and at most 2000 remains. In using the internal zero-frequency peak bound, the slack in the correlation with (−1)^T is used only once. The extra odd cost above is an actual pointwise loss, independent of that slack.

## Affine linear parts of F

In this case the linear part L of F is affine in the four index bits. Write d for its rank. Use the parallel-class inactive counts in [elliptic4.md](elliptic4.md) for its fibers. For each fiber with n inactive and t active points, minimize over the possible b values the sum of 7nb and the strongest of the three displayed or stated active bounds. Use p≥0,4,6 for g=0,1,2 respectively by the seven-bit Gram bound, since the degree-five part of P is abc times the pure u form. The preliminary costs at most 2576 are exactly

| g | r | d | Cost |
|---:|---:|---:|---:|
|0|0|4|2432|
|0|1|4|1664|
|0|2|3|2560|
|0|2|4|2016|
|0|3|2|2560|
|0|3|3|2512|
|0|3|4|2352|
|1|0|4|2240|
|1|1|4|2576|

At d=4 the sixteen linear parts are distinct. For g=r=0 at most one of the inactive parts costs weight 16, and the other five cost at least 48. This already fails with ten active charges of 176.

At g=1,r=0 the four minimum-40 positions form an affine plane. At most three can be inactive and the rest of the inactive weights are at least 56. With ten charges of 56 the total is at least 2576. Equality requires three of the four positions inactive, forcing the fourth into the image as an active position. Its zero-frequency cost is too high. At g=r=1 the eight minimum-48 positions form an affine three-space, so cannot contain all six inactive points, as required by equality.

For g=0 the polynomial P has degree at most four on each active cell. Its quartic part consists of a fixed form plus abc times the u component of L. This follows by the pair expansion of the exponent sign and the common fourth-order contribution from X. If that component varies with rank s≥1, at least four active cells have p≥8, and at least six if s≥2, by the parallel-class counts. Thus the preliminary cost increases by at least 384 or 576 respectively.

* At r=1,d=4 the inactive weights are at least two times 32 plus four times 48. Including ten peak charges gives 2112. The u component has rank at least one, so only s=1 can remain with 80 spare. All six inactive weights must achieve the stated minimum. The eight positions of weight 48 have the same u component. Since the image at s=1 consists of two full copies of the v frequencies, all eight occur. The four active ones add 80 each by the zero-frequency bound, impossible.
* At r=2,d=4 only s=1 can remain with 176 spare. Each fixed u component has either zero or four positions of weight 48, with all other weights 64. Thus the number of weight-48 positions differs from six by at least two. Each mismatch with the inactive set adds at least 112, by weight on inactive cells or the zero-frequency bound on active ones.
* At r=2,d=3 the u component must be constant. The Fourier support of φ=T(−1)^F therefore has size at most 512, since only five internal variables are needed up to an affine sign. The shifted identity and Cauchy as in [the factor analysis](ellfact.md) bound the scaled defects, before removing the origin, by 128(2√(512·5/8)+1/2)<4644. But the odd loss of at least 3232 and inactive weight cost at least 6·48·7 exceed this. Here C necessarily has weight one.
* At r=3 the u component must be constant. The common quartic must vanish since otherwise it costs at least 960 extra. On each of the seven hyperplanes of v avoiding the center of δ, F has mixed rank two and polar rank four. The quartic contribution from X there must cancel its nonzero divided square. The contribution from Z is identical, so on each C=0 cell the restriction of R to each such six-flat has weight at least four. The flats cover every point off the center four times. Hence B≥15·7, so the odd loss is at least 7·352+12·105, already impossible with six inactive weights of 56.

This rules out the stated triple-indicator case.

## The global lower bound on w

If the J class image has dimension at least two, at most four indices have zero class and w≥4·16+12·32=448. In dimension one only a zero class and a minimum-32 class can give w<416. They give 384 before corrections. On the zero-class half the unique minimizing correction must be used everywhere, since a change costs at least 32. Normalize the other class to the representative above by a common linear change and, if necessary, translations affine in x. On that half the linear part is affine since it is zero on the first half. Departures from the minimizing line therefore occur at least four times, unaffordable. Otherwise the optimal constant there varies affinely and any flip costs 64. This contradicts the required odd weight of the constant.

For a constant class only zero remains. After normalizing to δ(v) the linear coefficient vector must be nonzero somewhere by the preceding exclusion. If any u coefficient is nonzero, at least four cells have weight 64 and w≥448. Otherwise at least four cells have nonzero v coefficients, of weight 48 or 80, and all others have weight 16 or 112. The only way to have w<416 is four cells of weight 48 and twelve of weight 16. That requires constant term one precisely on the four cells of weight 48, again an even weight. This proves w≥416.
