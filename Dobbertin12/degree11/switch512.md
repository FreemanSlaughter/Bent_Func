# Completing the switched case at 544 and u=512

Use the [switching notation](switch544.md) with v nonzero, α nonconstant affine and u=512. Write s=v·y, m=L+β and M=s+m. The [pure cubic comparison](pure512.md) gives Δ≥1536 and excludes a pure y cubic of H. We finish both n=496 and n=528.

Put D′=D on s=m, using five coordinates b complementary to s. The required inequality, with subscripts e denoting the contribution at a label, is

    192(W+d) + Σ Eₑ + Δ ≤ 20352 or 25216,
    Eₑ = 224(cₑ−jₑ)+32(Iₑ−jₑ).

Here d=wt D′, c counts K on Q=α, I counts D′ on Q=α and j counts the overlap there of K with D′. In particular Eₑ≥0 and when D′ vanishes on a label we have Eₑ=224cₑ. The transform penalty uses U supported on Q=1+α, s=m with sign exponent K+D′+L.

## Local estimates

The [checker](check_switch512.py) verifies the following six-bit data. Call the polar of Kₑ+A the section polar. For a fixed polar the minima of the two weights of Kₑ on Q=0 and Q=1, allowing arbitrary affine terms, are as follows.

* Type I has pair (1,7). The polar is zero or the polar of Q. Adding R to K changes neither costs nor absolute transforms, so take zero. The minimizers are A on the first level and A plus one of the eight linear forms in C={0,y₁,…,y₆,Σyᵢ} on the second. Next weights are 15 and 13.
* Type II has pair (5,3). Both minimizers are unique and a change costs at least six. Up to adding Q to the quadratic part, these are precisely the 56 polars of (a+b)(a+c) for triples of distinct members of C.
* All others have minima at least seven and five with sum at least fourteen.

On L=0 each Wₑ is at least the weight of Hₑ outside A. A nonzero affine section costs at least 26 since any affine hyperplane meets the affine circuit A in at most six points. A rank-two section costs at least 11 since a four-flat meets A in at most five points. Rank at least four costs at least 16 by the quadratic weights.

The b polar of D′ is affine in e. It has the same variation as the restriction of the y polar of H to ker v by the relation D+H+δ+Lα of degree at most two. The section polar has the same variation as the y polar of H.

## A nonzero restricted polar

A constant nonzero b polar gives d≥128, already impossible. If it varies it is nonzero on at least eight labels, giving d≥64. Any nonconstant affine bit occupies at least four labels outside L, so W≥44. With Δ this costs 22272. We must have n=528. If the affine family of H polars has image dimension at least two, it is nonzero on at least six labels outside L, giving W≥66, too much. Thus its values are zero and a fixed polar P, since two nonzero values would cost even more. P has rank two since a higher rank gives W≥64.

The restricted polar of D′ is nonzero on exactly eight labels. On the other eight labels each nonzero D′ section would cost 16, already too much. Their cₑ sum is at most 13. The section polar is constant on these eight labels. Hence α is identically zero there, since a four-four split would cost at least 32 and eight ones at least 24. This polar must be type I, normalized to zero by adding R. On α=1 the section polar is P and D′ has its restriction to ker v. All eight such dₑ equal eight, since even one increase costs at least 8·192 on top of 22272+8·224.

The checker takes all 651 rank-two polars P and the three slopes v up to permutations of the seven nonzero elements of C. It charges 192 times four times the smallest weight outside A for a word of polar P, plus 8·224. On each α=1 label it minimizes 192dₑ+Eₑ over Kₑ=A+P plus affine terms and D′ of the prescribed polar and weight eight, independently. The number of m zeros there is two, four or six since L on an affine hyperplane has rank two. The total is at least 26368 even before Δ.

## A changing polar with zero restricted polar

Assume D′ affine in b on every label. It has total degree at most four by substituting s=m, so d is zero or at least 32. If d=0 then D=(s+m)P with P quadratic or lower and its quadratic part involving only e, as in the [zero restriction argument](switch544.md). This forces a constant y polar of H. A constant nonzero H polar is impossible since W≥110, leaving too little for either d≥32 or d=0 with c≥64. We first consider a varying H polar, so d≥32.

Write r for the number of nonzero D′ sections. They weigh 16 or 32 each. Every other label costs at least 224 or 672 according to α. With W≥44 and Δ≥1536 this forces r≤3 and d≤48. Indeed four occupied labels cost at least 192(44+64)+1536+224(8+4·3)>25216, and the bound increases thereafter. A family of H polars of image dimension at least two would force W≥66. Even with two occupied labels of total weight 32 this costs at least

    192(66+32)+1536+224(8+6·3)>25216.

Thus the variation is along one bit θ with polar difference s∧λ for a nonzero b slope λ. The b slope of D′ has cubic part λ times the cubic part of Lθ, which is nonzero by nonsingularity. Modulo λ it is quadratic or lower, so vanishes since r≤3. Its support has positive even size by degree, hence consists of two labels. Thus d=32 and D′ has slope λ at each. The allowance for ΣEₑ is at most 9088 with n=528. The case n=496 is already impossible by the 26 units of 224 on the fourteen ordinary labels.

If θ and α are independent, each value of θ has a four-four split. Even after deleting two labels the minima cost at least 224(64−14), using the dominated pairs (1,7) or (5,3). Hence θ equals α up to a constant. On α=0 the polar must be type I, since otherwise the ordinary labels cost at least 224(6·5+8·3). Normalize it to zero. The other polar s∧λ must have minimum at most five on Q=1 since 224(8+6·7)>9088.

The checker finds only type II in the form of a triple from C, with s a sum of two of its members. Under permutations of the seven nonzero members there are three cases. Representatives for (s,λ) are (1,2),(3,1),(3,5) in binary mask notation. On the exceptional labels allow either constant for D′ of slope λ. Testing the 128 affine corrections to K gives Eₑ at least the ordinary minimum minus 64, and at least that lower bound plus 2112 if the optimum is complemented. Above the base

    192(44+32)+1536+224·32−128

only 2048 remains. The slope of K relative to the prescribed optimum has degree at most two in e, as the optimum depends just on α. A nonzero slope thus has at least two ordinary exceptions costing at least 2·6·224. Consequently K is optimal everywhere, since complementary choices also cost too much. The checker tries all pairs of exceptional labels with both constants on each. It gives Δ≥6480, exceeding 1536+2048.

## H affine in y

The section polar is now constant. Using the dominated pairs as before, the unoccupied labels contribute at least 224(64−7r). With Δ≥1536 and r≤d/16 this implies d≤64. At d>0 we have W≤40 by the same bound with d≥32. In particular at most one H section outside L is nonzero.

The b slope of D′ is quadratic or lower in e. If nonzero it occupies at least four labels, giving d=64 and W≤17. Thus H vanishes outside L. Each coefficient of its y slope is quadratic or lower and supported on L, hence zero or L by the [four-bit check](switch544.md). Now the b slope of D′ is affine plus a multiple of L, so it occupies at least six labels, impossible.

The b slope of H therefore differs from zero by an affine term plus a multiple of L, hence vanishes off L. Write η for its s slope. If d>0 and η occurs on the single possible label outside L, this costs at least 26 and forces d=32. But D′ is now a word on e with fourth coefficient that of δ+Lη, since the s slope of D differs from η by an affine bit. The parity of Lη equals that of η outside L by the degree of η. Hence D′ would occupy an even number of labels, impossible. A constant-one H section off L costs 56. So when d>0 all slopes of H are multiples of L, D′ occupies an odd number of labels and d=32.

### Zero D′

Here the fourth coefficient of Lη equals one. Thus W≥26 and c≤83. The slope of K+A after removing its common quadratic part is affine in e modulo s. Its s coordinate has quadratic part that of η. For type II the difference from the pair of optimizing slopes has weight at least four by this quadratic part, giving c≥64+4·6, too much. For type I take polar zero. On α=0 every slope must vanish, since a nonzero slope there occupies at least two positions and costs 28 extra. On α=1 the slope takes two values differing by s, each four times. Indeed the s slope vanishes on α=0 and has nonzero quadratic part, so is α times a nonconstant affine bit on α=1. Both slope values minimize up to constants, since four nonoptimal slopes would cost at least 24 extra.

On s=m the switch of slopes changes the sign only by a label sign. For arbitrary label signs the transform test below gives Δ≥4720, leaving less than 14·224 for a complement of an optimal word. Thus the only signs to consider in addition to L are given by αm times an affine bit. In this test Δ≥6032 for n=528 and Δ≥5184 for n=496, both exceeding the allowance after 192·26+224·64.

### D′ one entire label

Here the y slope after removing the common quadratic part is affine in e plus a multiple of L. The fifteen ordinary labels have total c at most 78 by the budget. Only types I and II are possible, since otherwise even omitting a label costs at least 7·7+8·5.

For type II the difference from the two prescribed slopes has the same form, so if nonzero has at least five ordinary exceptions. This costs at least 59+5·6>78. No ordinary complement is possible either, since it costs at least 22 extra. Allowing either sign on the exceptional label gives Δ≥6016 at n=528, more than 25216−192·32−224·59. At n=496 even Δ≥1536 suffices.

For type I take polar zero. A nonzero slope anywhere on α=0 occurs at least twice by degree. Only one can be ordinary since 57+2·14>78. Thus the exception is on α=0, the ordinary total is at least 63+14=77, and its exceptional Eₑ is at most 288. The checker shows that a slope there other than zero or s costs at least 1440. Both deviations therefore have slope s, since a quadratic word on three bits has even weight in every coordinate. Modulo s the slope vanishes on α=0 so it is constant on α=1, as L has nonzero polar on α=0. Every ordinary slope on α=1 is optimal. On s=m we have the optimizing patterns up to arbitrary label signs. The resulting Δ≥4720 is too large.

If instead the slope vanishes on α=0 it is constant on α=1, again by the rank of the restriction of L. It must be optimal since seven deviations cost at least 42 extra. Arbitrary signs give Δ≥4720, ruling out any ordinary complement since 192·32+224(57+14)+4720>25216. For an exceptional label on α=0 use ordinary total 63 and Δ≥5344 at n=528 or Δ≥4720 at n=496. For an exception on α=1 the checker gives Eₑ≥416 for any choice of K. The one-flip test gives Δ≥6144 when n=528, more than 25216−192·32−224·57−416. At n=496 the general 1536 bound suffices.

## Reproducing the transform tests

Change coordinates only after deriving each W bound. Translate e so m is L or its complement. This changes the sign of L by a character and an overall sign, preserving the penalty. Permuting the six labels in the affine circuit of L takes α to e₁ or 1+e₁. These suffice since α takes value one at two or four circuit points and the points span affine four-space. For each α and v the value of n fixes the constant of m.

The seven nonzero members of C permute freely by the [six-bit symmetry](pure512.md). For the constant section polar tests take a representative of each triple type according to whether it contains zero, or the zero polar with the optimal second slope zero or y₁. Try all 63 nonzero v. Use the minimizer on each α level and multiply by the sign of L. In the one-flip test allow a change on any one label or none. In the split test multiply by the sign of αm times each affine bit. For arbitrary signs on labels, quotient by affine signs, fixing five affinely independent labels. Group identical columns of the partial y transform and compute all 2048 signed four-bit transforms with their multiplicities. Every transform comparison uses the exact unnormalized sum defining Δ.

This completes the exclusion for v nonzero, u=512.
