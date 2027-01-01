# A single radical variation at weight 572

Let J be a quartic on eleven bits with fourth part Γ(Q), where Q is an alternating form of rank ten. At weight 572 there is **exactly one affine class**. In ten coordinates x and the radical bit z a representative is

    J=B+zL,    B=1+σ₃(x)+σ₄(x),    L=x₁(1+x₂+x₃+x₄).

Here σᵢ denotes the elementary symmetric function. The polar Q is that of σ₂(x). The two sections have weights 232,340. The normals of L pair to one under the inverse polar (ones off the diagonal). Thus the polar of L has rank two and adding it to Q leaves rank eight. This classification concerns J alone.

## Section bounds

Use the [quartic argument at 564](gap564.md). Writing J=B+zL, the case L=0 is impossible by divisibility by eight. A nonzero affine L costs at least 696. The same product floors leave polar ranks d=2,4,6,8 for L and respective weights m=256,384,448,480.

At rank eight the product B(1+L) has weight 46. The [checker](check_vary572.py) verifies that the complementary polar rank is two by the simultaneous normal forms. The four sections in the rank-eight argument at 564 thus have at least ten ones each, and each pair together has at most 26. The two sign sums there total at least 2(136−2·26)=168>160. Hence all four product sections coincide, contrary to total weight 46.

Choose a minimum affine transverse section B. Then b=wt B is a multiple of four, and the transform D of L(−1)^B has peak D(0)=572−2b≥√m. Thus b≤276. At 276 the [congruence argument](gap540.md) for peak 20 gives m≤248, impossible. The [ten-bit models](vary568.md) at b≤272 leave seven possibilities.

## Rank two

Test all 697004 affine eight-flats for each B as at [560](vary560.md). Every match with the prescribed D(0) has peak 108. Thus only b=232 is possible. The checker finds 7920 matches there.

All of them belong to the orbit of the displayed L. Use [odd subsets of twelve points modulo complements](split10.md), with coordinates (x,parity x,1). Permutations act affinely and preserve B. Fix any two-element set and any disjoint three-element set. Impose even parity on the pair and odd parity on the union of the triple with one member of the pair. Either choice of member gives the same flat because of the first equation. The pair {1,12} and triple {2,3,4} give the displayed L. The normal space, represented by even subsets modulo complements, has one pair and two four-sets, whose intersection is the chosen triple. Hence the 66·120=7920 choices all give different flats, proving transitivity.

## Ranks four and six

Repeat the [signed comparison at 568](vary568.md) with the required negative sum of magnitude

    N=b+2^(d/2)(b+m−572).

These are counts before the peak test for rank two and before the quadratic sign test for ranks four and six. In the last two columns take just the full clique representative at 232. All signed comparisons fail.

| b | Model | Flats | Rank 4 spaces | Rank 6 spaces |
|---:|---:|---:|---:|---:|
|232|1|7920|1|1|
|260|1|42|127|302|
|264|1|0|47|262|
|268|1|0|45|232|
|272|1|9|43|56|
|272|2|12|9|51|
|272|3|0|2|32|

For b=232 the [clique bound](model548.md) at rank four gives at most 400 without a full clique, below 408. At rank six N=1096. If the space contains at most fourteen large edge frequencies the absolute sum is at most 14·48+49·8=1064. Sixteen edges without a full clique give at most 1016 as at 568. The [coset partition](quartic10.md) permits no intermediate count between sixteen and the full 21, and fifteen requires a six-point clique. Indeed the dependent exception gives at most ten edges. With components of sizes at most five, the sum of their sizes minus one per component is at most six, giving at most thirteen edges by convexity.

In the fifteen-edge case the six-point clique supplies the five-space of all even subsets of its six points. A vector outside that five-space uses between one and three outside points after complementation. By adding even subsets of the clique we can choose its inside part arbitrarily of the same parity as its outside part. In particular we can complete it to a six-set. This and the six-set of the clique give two distinct zero frequencies of the indicator transform. The absolute sum is therefore at most 15·48+46·8=1088, insufficient.

Run **python3 check_vary572.py** in this directory with NumPy 2, keeping assertions enabled.
