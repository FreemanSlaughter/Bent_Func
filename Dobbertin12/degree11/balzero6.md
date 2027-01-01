# Balanced weight, zero free pairs and residual rank six

In the [balanced varying-matrix comparison](balvar8.md), suppose both coefficients of uv vanish, the variation has dimension two and the restricted polar Q has rank six. **This branch is impossible.** We use the four classes of 64 points jointly. The last step sums four restrictions of one paired coefficient.

Use that comparison's conventions, including masks in v,u,z order, j+f≤3128/28, and the cost 3/14 per active parity error. Put Q=p₁+p₂+p₃ in paired coordinates and C its divided square. Work with the common residual polars of the labels, using two-digit codes for their half-ranks before and after adding Q. Denote the z polar by S. Each function's matrix masks run over 0,1,2,3. The two functions may have different offsets. The estimates below are summed over all classes for each function separately.

## Prices for J

Use the original prices, strengthened as follows.

* On the zero-matrix class, a one-dimensional span of rank two costs at least 11. Freeze the other two internal bits after choosing a single representative label. A nonminimum weight gives at least 16. For a minimum weight, the support is a four-flat. On each of the three avoiding hyperplanes C stays nonzero, giving at least two constant errors, hence three after accounting for multiplicity. This adds three to eight.
* On a nonzero class a, let λ be the radical label with polar of mask a. The price is 16+wt(λ)/4 plus half the weight of the paired constant discrepancy D off λ. If the polar of λ has rank two, weight above 16 already adds four beyond the minimum. At weight 16 consider the three avoiding hyperplanes. On each, the two other polars may be represented by any basis modulo that of λ. If one representative is zero, D retains top C there, adding at least 3/2 to the class price. If all three nonzero free polars have rank two, their factor planes share a form, so the avoiding hyperplane for that form gives at least one additional unit.
* If both free polars vanish, take j≥72. A nonzero free label on the zero class gives at least 16 there. A nonzero radical label on another class raises its 20 to 24, sufficient with the zero-class floor eight. Otherwise the [two-bit shear](mv8.md) removes the free labels on all classes. Writing the remaining constant as B and the z label as L gives j=48+wt(B)/2+wt_{a=0}(B+L)/2≥48+23+4.

Suppose exactly one free polar vanishes, with mask b. Write R for the other free polar, repeated twice. On the class of mask b the top of D is C+RS. By the six-bit Gram argument a nonzero top of dual rank k gives weight at least k+2. The verifier tabulates the minimum such rank, allowing zero, for fixed types of R,S,R+S. For R of types 12,21,30,31 it suffices to take p₁, p₁+p₂, Q, Q+x₁x₃ respectively, by complementary splitting or transitivity on isotropic planes. It enumerates all 2¹⁵ choices of S and tests the ranks. The same lower bound holds for a nonzero affine radical label, which costs eight extra.

For R of type 30 or 31 the two other nonzero classes have D of top C since one paired polar can be taken zero. The six-form RC is nonzero, as the symplectic trace is odd. Thus (1+λ)D has odd weight in each, adding one unit overall. When the entire polar span has dimension one the same argument with the single label on the zero class adds one more unit, averaging over the other two internal bits.

## Exact label counts for F

On each class a enumerate the weights x,y,z' of the three inactive projections. On a≠0 take mask a first and use ranks I,K,K as in the original check. On a=0 use masks 1,2,3 and I,I,I. Use ordinary six-bit quadratic weights, count triangles and perimeter, and multiplicativity of normalized nonzero biases when two polar ranks add to the third. Write s=64−(x+y+z')/2 for the inactive zero count. The active zero count t is s on a=0 and 64−x−s otherwise. Let e count inactive constant errors at zero labels. If s=64, the constant has top C+QS. Use [the six-space observation](balvar8.md) to take at least eight errors at types 03,30,13,31, at least six when both half-ranks are at least two, and four otherwise.

On each class where the paired coefficient of the active parity π has nonzero quartic top by the original product test, charge at least four errors. Two more observations are useful.

1. On a nonzero class where the first projection vanishes and both other projections have zero polar before adding Q, an affine shift in z gives F locally in the form A+zu+zL, up to a free-bit basis change. The shifted index quadratic q' still has polar Q. On q'=0 the inactive constant at z=0 gives at least one error by the volume coefficient of (1+q')A. Take e≥1. On the same set at z=1 the active derivative of π along u is A plus a cubic or lower, forcing at least one error per setting of the remaining bit.
2. For any free direction, on the active graph z=1+q and at fixed other free bit, this derivative has degree-six part

       H(C+QS),

   where H is the active label polar in that direction. Indeed the integer difference of X is four times the label plus eight times a word of degree at most four before restriction, whose z coefficient has degree at most two. This follows from integer coefficient divisibility and the lift of a quadratic bit. On the graph this still contributes degree at most four. The sign expansion contributes the product of the label with the active constant plus lower terms.

With exactly one zero free polar, the two classes 0,b have derivative tops R(C+QS) and (R+Q)(C+QS) in a direction with nonzero polar. Their sum is the volume QC, giving at least two errors over these classes. On the other two classes H=Q in one direction, hence at least two per class. For R of type 12 or 21 use six per class instead, since the paired coefficient has top QR of dual rank four. The original paired-product charge in the dependent case involves only these latter two classes.

There are two refinements for R of type 21.

* If S is of type 30 or 31 and S+R has type 12, on class b with x=0,s=48 take e≥3. Split Q=R+p₃. The 48 positions are three parallel four-flats avoiding a minimum label of polar p₃. On the four coordinates of R, S restricts to R since Q+S vanishes or shares a factor with p₃. Thus C+QS restricts to the volume on each flat.
* If R,S,R+S all have type 21, take e≥1 on class zero at s=40. Indeed the inactive nonzero projections then coincide and have polar R. We have RS=C, since the complementary rank-two projections split into three symplectic pairs. Thus R(C+QS) is the volume.

## Combining the charges

Use the replacement tests in [the original proof](balvar8.md), now at the actual s. Include (64−s)/4 throughout. Write A for the extra price using the restricted replacement, B for the larger of this and the full-class replacement, and E for the direct floor e/2. Raise both A and B to at least E. Take the maximum of

    Σ Bₐ,
    B₀ + Σ_{a≠0} Aₐ + H(Σ_{a≠0} tₐ)/56,
    E₀ + Σ_{a≠0} Aₐ + H'(Σ tₐ)/56.

The restricted replacements on nonzero classes use only inactive zero-label indices. Their active labels are nonzero there, so the zero-frequency tests on active zero labels are disjoint. H' improves H by replacing the square root by the [chord bound](plane1088.md). Indeed on the whole space the active zero-set indicator has degree at most six after graph substitution, so its support has even size and xor zero. The signed Walsh magnitudes are all in the same residue class modulo four. Add the parity prices separately.

## Check and final contradiction

Run [the verifier](check_balzero6.cpp) next to the original check.

    c++ -std=c++17 -O3 check_balzero6.cpp -o zero6
    ./zero6

The original 338 assignments reduce to 15. In every one, up to free basis change, the polar of mask 1 is zero and the polar of mask 2 is Q. Also j≥82, improved to 85 unless S=Q.

Write the active paired error coefficient as the product of the two active labels plus U(x,1+q), with U quadratic or lower. In matrix-mask order 0,1,2,3 the **inactive** label polars, in v,u order, are

    (0,Q), (0,0), (Q,Q), (Q,0).

Hence the inactive zero counts are at most 36,64,36,36. This costs at least 21. Classes 0,2,3 each force two active errors by observation 2. If class 1 has fewer than 64 zeros it has at most 32, adding eight, already impossible. Otherwise its e adds at least four units for S=Q and two in every other case. If the affine projection in any of the other three classes (respectively first, sum, second) is nonzero, there are at most 20 simultaneous zeros there. Indeed a nonsingular six-bit quadratic has at most 20 zeros on a hyperplane. This adds four, again exceeding the ceiling since 82+21+4+4+18/14>3128/28.

Thus the active label pairs on the four classes have form (0,H₀),(0,1),(1+H₂,H₂),(1+H₃,1), with each Hᵢ having polar Q. Their products sum to 1+H₃. In common affine coordinates on the six-dimensional residual space, the four restrictions of U(x,1+q) sum to a word of degree at most one. Indeed U(x,1+q) has degree at most three in x, and summation over the two class bits takes a second derivative. Therefore the four paired coefficients sum to a nonsingular quadratic, forcing at least 28 active errors. Even 82+21+4+28·3/14 exceeds 3128/28, completing the exclusion.
