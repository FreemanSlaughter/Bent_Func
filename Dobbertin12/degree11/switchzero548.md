# Switched u=512 at 548 with H=0

Use the [uniform penalty notation](delta548.md), biased t and v nonzero. We exclude **H=0**. In the [paired costs](switch532.md) write p for the count of K on M=1,R=0, and C for the total weight of K on R=0. Let d count D on M=0 and d₁ the part with R=1. Thus

    E=7(k+p)+6(d−i)=6C+k+p+6d₁+6i,
    32(E+6W)+Δ ≤ 32·628 or 32·780,   E+6W ≤ 548 or 700

at n=496 or 528. For the equality use K=F₀+D on M=R=0, so C=k+p+d−d₁−2i.

## Normalization

Translate e so M=L+b+v·y with b constant, possible because L has nonsingular polar. Under this translation δ changes by L times an affine word plus a quadratic or lower word. Indeed δ has fourth part σ₄ and its translation difference has third part σ₂ times the polar derivative of σ₂, by expanding square-free monomials. The translated old L is L plus an affine word. Thus D restricted to M=0 still has the form δ plus a quadratic or lower word in e,y, substituting L=b+v·y in all cubic products with L. This uses D+H+δ+Lα quadratic or lower and H=0. Similarly K=A plus a quadratic or lower word. Permuting the five coordinates of (y,parity y) preserves Q,A and allows v·y=y₁ or y₁+y₂.

On an outer level L=0 of e the minimum weight of δ plus a quadratic of fixed polar P after affine adjustments is μ₀. Write μ₁ for the analogous inner minimum. Each level occurs eight times as we vary y with M=0. As in the [label tables](check_label548.py), the possible minimum pairs are (1,7), (5,3) or pairs with both entries at least five and first entry at least seven. For the two low pairs the [checker](check_switchzero548.cpp) verifies all counts used below directly.

## Restricting K

Choose e coordinates (α,π) with π on five bits. On R=0 substitute α=Q. A nonzero π polar in K would give C≥16·8 by the five-bit quadratic minimum, impossible. Thus its π slope there has the form affine in y plus Q times a vector. If nonzero it occurs on at least six y values. The bound E≥6C excludes eight or more such values. A nonzero component has even weight at least six, and two distinct weight-six supports have union of size at least nine since their symmetric difference has weight at least six. Thus exactly six or at least eight occur.

For each y let I count D on M=R=0 there and J count its overlap with K there. Locally the cost is

    Eᵧ=6dᵧ+I+7Cᵧ−8J ≥ 7Cᵧ−J,

using subscript y for the local counts. On a marked y where the π slope is nonzero, K has sixteen ones on R=0, forming an affine four-flat of e. Its intersection with M=0 has size at most twelve since the restricted polar has rank at least two. Thus six marked values charge at least 600. The other ten values cost at least six times their combined D weight, at least 22 by the minimum pairs and the limit of eight occurrences per level. This exceeds 700.

Consequently K on R=0 is a bit of y alone. It has odd weight since it is A plus a quadratic and Q times an affine word. Three or more positive y give C≥96. Four or more exceed the budget immediately. Three cost at least 3(224−20) since M=0 meets an α level on at most twenty labels. The remaining thirteen cost at least six times their combined D weight, at least 43. Hence there is a unique positive y=w. In particular K=[y=w]+Rλ(y) for affine λ, since the discarded π slope was identically zero and the dependence on α is affine with affine coefficient in y.

## Restricting D

The positive y charges at least 204. Thus

    8 min(μ₀,μ₁)+7 max(μ₀,μ₁) ≤ 82.

Modulo adding the polar of L, the checker retains just one polar with (1,7) and 56 with (5,3). For (5,3) the minimizing affine corrections are unique, and the next cost is at least six greater on each level. The preferred e slope interpolated on the two levels is affine in y. A discrepancy therefore costs at least 7·6 extra in d outside w, exceeding 82 since the other fifteen already cost at least 59. For (1,7) the preferred outer slope is unique and a miss costs at least fourteen extra. Even three misses outside w are impossible. Hence the actual affine slope is constant on that hyperplane of y, so constant on the other hyperplane too. It must take one of the eight minimizing inner slopes there, since otherwise at least seven misses outside w cost six extra each.

With these slopes fixed, the preferred constants interpolate affinely in y. Any discrepancy is quadratic or lower, so occurs at least three times outside w. Even the smallest complement penalty is fourteen, impossible. Thus d=64. There are only 64 choices for D on M=0.

## Exact transform test

Use both b, both v, all 126 nonconstant affine α and all sixteen w for each of these 64 choices. The exponent for the even test on M=0,R=1 is [y=w]+D up to an affine sign since there K=[y=w]+λ(y) and the original L is affine on M=0. Set

    E=608+Σ I−8I at y=w,

where the sum covers all y. The C++17 checker first compares 32E+2560 with the budget, then uses the exact Δ. Of 516096 comparisons 258048 reach this final test. All fail by at least 848. Compile with optimization alongside channel532.hpp.
