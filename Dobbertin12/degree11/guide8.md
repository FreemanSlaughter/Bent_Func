# Polar rank eight in twelve variables

[Summary](../RankEight.pdf) · [Earlier rank-six results](guide6.md) · [Weight bounds](allranks.md) · [Verification script](verify_eight.sh) · [Output](eight_checks.txt) · [New checks](verify_extension.sh) · [New output](extension_checks.txt) · [Follow-up checks](verify_tail.sh) · [Follow-up output](tail_checks.txt) · [Final constant-matrix checks](verify_variation.sh) · [Results](variation_checks.txt)

**Earlier reduction.** If f is a balanced Boolean function of degree eleven on twelve variables with unnormalized Walsh peak at most 72, then at polar rank eight the weight of T must be 1024 or 1088. The weight-960 argument and the cubic exclusions at 1024 and 1088 rule out the pure radical cubic at every weight. At both surviving weights the two alternating matrices on the radical must vary with x. Their linear parts are equal and nonzero. At 1088 the F matrix must also attain zero. This is a computer-assisted proof draft for independent review.

**Subsequent result.** The [weight-1024 proof](fullvariation.md) and the [last weight-1088 exclusions](rank8complete.md) complete the proposed rank-eight exclusion. The counts below describe the earlier stage.

## Definitions and coverage

In the [normalization](linear11.md) the parity of W/4 is a nonzero linear form. On its eleven-dimensional kernel define T=W/8 modulo two. Let X,Z be the two halves of W/4 after a common signed character multiplication, X on the kernel. Put r=(−1)^T, F=(X−2T)/4 and J=(Z−r)/4 modulo two. The [common bounds](allranks.md) give degree at most two for F+J, with common quartic part for F and J

    C = Σ_{i<j} pᵢ pⱼ,         pᵢ=x_{2i−1}x_{2i},         1≤i≤4.

Use x for these eight bits and v for the three bits in the radical of the polar form. Write q=Σpᵢ. In suitable bases T is q at weight 960, q+z at weight 1024 with z a radical coordinate, or q+x₁+x₂ at weight 1088. Some arguments allow affine changes of coordinates, transporting the distinguished origin in the Parseval estimate.

Call T=1 active. Let j=wt(J)/8, h=wt((1+T)F)/8 and ρ=E[rZ]. A useful common bound is

    28(j+h) + Σ_active(324−X²)/32 + 64(16−2ρ) ≤ 2992, 3128, 3264

respectively, using X(0)=0. In particular the last term is nonnegative by the quadratic spectrum. For active g=(−1)^F and π=(X−2g)/8 modulo two, use 324−X²≥192π+4(18−gX) or 324−X²≥224π. See [the cost calculation](const960.md) for the frequency estimates. Different notes use a factor 28 in their units or use the equivalent J* for the single cubic.

On v the two functions have the same pure cubic, either zero or the product of all three bits. If zero, their quadratic parts on v give alternating matrices depending affinely on x with the same linear part. This splits the zero-cubic case into constant and varying matrices. If both matrices vanish, write F=A+M·v and J=B+L·v. These labels are vector-valued functions of degree at most two. Corresponding components have the same polar. The **polar span** is the span of their three polar forms.

## Weight 960

| Exhaustive cases | Arguments |
|---|---|
| Nonzero pure cubic | [Centering and scalar comparisons](cubic8.md) |
| Zero cubic, varying matrices | [Variation of dimension two or three and the first lines](mv8.md), [remaining lines](mv8line.md) |
| Constant matrices, either nonzero | [Paired internal variables](const960.md) |
| Both matrices zero, polar span at most one | [Last part of the constant case](const960.md) |
| Both matrices zero, polar span at least two | [Label planes and triples](many960.md) |

The last comparison uses rank triangles for three forms adding to zero. One may add T to two members. A triple with T added to all three sums to the polar of T and is not tested as a zero sum. The additional cases from this distinction are included in the constant and affine arguments.

## Weight 1024

**No nonzero pure cubic remains.** The [original comparison](cubic1024.md) gave 40 profiles, including ten compatible with full polar span two. The [scalar comparison](scalar8.md) excludes seven of the ten. The [multi-frequency tests](span8.md) exclude the remaining three and also address full polar span three using the [three-polar bounds](three.md). There are 33 two-label profiles overall. The 41 assignments of the auxiliary quadratic data count refinements of those profiles.

With zero pure cubic write v=(u,v',z) so u,v' are the two free bits on each graph of z determined by T.

* For constant matrices the [balanced constant analysis](constbal8.md) and [affine comparison](manybal8.md) exclude both matrices being zero, all cases with a paired term on the free bits of F, and the case of a paired J with zero matrix in F. With the remaining term zu in F, the [coupled parity argument](gram8.md) excludes paired J. For J affine in the radical bits the [polar-span proof](zu8.md) excludes span at least two. The [small-span tests](lowzu8.md) leave 19 scalar rows when the second free label N vanishes. The [final scalar comparison](scalar1024.md) and its linked section arguments exclude these, including the [symmetric minimum case](sym1024.md). A nonconstant affine N is excluded by the [positive-span](nlinear1024.md) and [zero-span](zeroN.md) hyperplane proofs, and a [positive-rank N](npos1024.md) by the mixed parity test. Constant one was already excluded. **This completes the constant-matrix exclusion.**
* For varying matrices the [paired F proof](pairvar8.md), [balanced comparison](balvar8.md) and [paired J case](balpairj8.md) exclude a constant coefficient one on the product of the free bits in either map. Both coefficients must vanish or both must vary. There are two separate reductions.
  * When both coefficients vanish, variation has dimension at most two. In dimension one the [line comparison](bal_line.md) and [final independent cases](bal_line_end.md) leave 223 dependent projection rows, now excluded in the [first](detline1024.md) and [second](detline_tail1024.md) line proofs. In dimension two the [rank-six argument](balzero6.md) forces residual rank four. The [nine-bit argument](balzero9.md) forces dependent residual free polars and either one or two rank-two projections among the three global free projections. The [final comparison](balplane.md) excludes this entire dimension-two branch.
  * When both vary, the [line exclusion](uvline.md) forces dimension two or three. The [plane comparison](uvsix.md) excludes residual rank six and leaves 313 numerical rows at rank four. The [refinement](uvrefine.md) leaves 150, excluded by the [shared coefficient test](detplane1024.md). In dimension three, the [initial sieve](bal3.md) and [further comparison](detthree1024.md) leave 74 ordered assignments in 21 symmetry classes.

## Weight 1088

* The [nonzero pure cubic exclusion](cubic1088.md) uses signed internal means.
* With constant matrices, the [first comparison](const1088.md) and the [last paired case](paired1088.md) force the F matrix to be zero.
* When both matrices are zero, the [scalar and dependent-polar proof](dep1088.md), [initial plane test](plane1088.md), [last two triples](plane_end.md) and [three-label proof](space1088.md) exclude all dimensions of the label space.
* Thus in the constant case **only affine F and paired J remain**. The [paired J calculation](pairj1088.md) leaves 25 rows with two independent scalar components of M and five with three. The [new comparison](leaf8.md) excludes all five three-label rows and seventeen of the two-label rows. The [log](tail_checks.txt) lists the eight after the minimum-support argument. Each ik.u.v records two half-ranks and the inactive and active weights of a projection. The [two-flat comparison](first1088.md) excludes row one. [Three simultaneous first differences](blocks1088.md) exclude rows two through eight. **All 30 constant-matrix rows are excluded.**
* With varying matrices, F must attain the zero matrix by the [line](off1088.md) and [plane](planeoff1088.md) exclusions. On a varying plane [residual rank six is excluded](sixplane1088.md), leaving rank four. See also the [initial bounds](mv8.md) and the [three-dimensional comparison](three1088.md), which leaves 21 numerical profiles in dimension three. The [joint test](full1088.md) and [determinant proof](full1088_end.md) exclude all 21, leaving dimensions one and two at that stage. The [plane analysis](detplane1088.md), [zero case](detplane_zero.md), [offset case](detplane_off.md) and [final sign tests](detplane_tail.md) exclude dimension two. The [line analysis](detline1088.md) leaves 51 profiles, excluded in the [final comparison](rank8complete.md).

## Auxiliary results and reproduction

* [Quartic weights through 62 for fixed cubic part](quartic8.md)
* [Bounds for C+qP](twisted8.md) and [zero and linear-factor tests for C+AB+qQ](pencil8.md)
* [A Walsh bound for arbitrary signs on a 6 by 10 rectangle](rectangle.md)

From the extracted project directory run `bash degree11/verify_eight.sh`, `bash degree11/verify_extension.sh`, `bash degree11/verify_tail.sh`, `bash degree11/verify_variation.sh` and `bash degree11/verify_frontier.sh` with Python 3.10 or newer, Bash and g++ with C++17 support. Assertions must be enabled. See also the [new results](frontier.md) and [frontier log](frontier_checks.txt). The [saved output](eight_checks.txt) records finite comparisons. Intermediate lists can include cases excluded by the subsequent mathematical arguments. The earlier ranks have separate checks in the [project instructions](../README.md). No search over all twelve-bit truth tables is claimed.
