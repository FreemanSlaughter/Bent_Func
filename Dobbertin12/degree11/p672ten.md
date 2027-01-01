# The last seven ten-dimensional pencil models at weight 672

**P03, P07, P15, P27, P28, P31 and P32 are excluded.** Together with [the original pencil calculation](pencil672.md) and [the P10 comparison](cubic672.md), this excludes 32 of 41 classes with a zero nine-flat. All nine remaining classes in that classification use all eleven variables. This note addresses the seven models above only.

## Phase cover

Use the [degree-nine phase notation](phase576.md) and the [P representatives](pencil672_checks.txt). In each model the residue T has a ten-bit core and ignores the last coordinate. Up to affine terms every phase has the form

    q(x,t)=T(x)+g(x)+t λ(x),

where g is homogeneous quadratic and λ is zero or a nonzero linear form. The [generator](p672ten.cpp) uses the [two-stage orbit method](phase608.md) and the [section tests](pencil672.md). The same [driver](check_p672ten.py) runs all seven models.

First take representatives of the λ orbits. The generator checks every derivative symmetry against T and verifies the extra [affine symmetries](p672tenextra.json) supplied by signed Walsh matching on T. The linear parts used here are involutions. The λ orbit sizes cover zero and all 1023 nonzero forms. For each representative, reduce g modulo contractions of the cubic by translations and modulo products of λ with linear forms by shears in t. Enumerate the remaining quadratics in two stages, first on a projection, then using stabilizers on its fibers. At both steps any subgroup suffices. The generator checks invariance of the projection kernel and counts the elements visited on each fiber.

The projection uses products of core variables with both indices in 2 through 9, after the following omissions. Indices start at zero.

| Model | Additional products omitted |
|---|---|
| P03 | Those involving 3 |
| P07 | Those involving 2 |
| P15 | Those involving 4 |
| P27, P28 | Those with both indices in 2 through 5 |
| P31 | Those involving 5 |
| P32 | Those with both indices in 4 through 7 |

Two simplifications keep the computation small. Let H be the sign Walsh transform of T+g on the ten-bit core. The full transform values at each frequency y are H(y)±H(y+λ), directly by summing over t. Also, restricting to a label given by coordinates 0,1 removes all quadratic terms meeting those coordinates from the polar of the restriction. Thus the four section costs can be cached using only the other 36 quadratic coefficients.

## Exclusions

Write D for the even defect, e=3c+4z₁, and S for the cumulative sum of the largest absolute phase Walsh values in decreasing order. Use

    D even, D≥296,    b≤floor(4(D−295)/3),
    144≤e≤floor(S(1024+D/2)/32)−128−4D.

First test the spectral bound at D=296, then apply [the nine-flat costs](phase576.md) at every allowed D as in [the pencil proof](pencil672.md). The generator takes steps of two through 698, updating S by one term each time. The bound on e decreases, and Cauchy–Schwarz excludes the endpoint and all larger D. The unused-coordinate pair moment is retained when applicable. On every surviving record a direct eleven-bit Walsh transform and the four polar matrices are checked independently. All have nonzero λ and all four phase ranks six.

For the table let A be the weight of the inactive B section on label zero. Write Gᵢ for the divided squares of the four phase polars. The final three columns partition the section survivors.

| Model | Cover | Spectral | Section | Coupled | A=32 only | Full volume test |
|---|---:|---:|---:|---:|---:|---:|
| P03 | 2660932 | 2422843 | 1627 | 742 | 769 | 116 |
| P07 | 483293 | 457866 | 219 | 219 | 0 | 0 |
| P15 | 874816 | 762758 | 877 | 729 | 136 | 12 |
| P27 | 890231 | 868479 | 128 | 128 | 0 | 0 |
| P28 | 206054 | 196090 | 21 | 21 | 0 | 0 |
| P31 | 1652284 | 1591688 | 202 | 65 | 109 | 28 |
| P32 | 1156990 | 1110587 | 38 | 38 | 0 | 0 |
| Total | 7924600 | 7410311 | 3112 | 1942 | 1014 | 156 |

* **Coupled.** The form λ is a nonzero combination of the two label coordinates. There are 1024 Walsh magnitudes 64 and the others vanish, hence 3(b+c)+4z₁≤740. Apply the [coupled-direction calculation](pencil672.md) along t. In the stationary case A=0 is impossible since c≥256. For positive A the minimum of the stationary lower bounds on 3(b+c)+4z₁ over all three slopes is 848 for P03, P07, P15, P27 and P28, and 960 for P31 and P32. In the moving case the shared cubic increases the rank of the three stacked inactive evaluation matrices by 56 in every model, giving b−A≥8 and A+c≤238. Multiplication of linear forms by every Gᵢ+Gⱼ with i≠j has rank at least seven. The moving comparison cited above now excludes A<64 by the individual bounds. For A≥64 at most one odd section can weigh 32, so A+c≥64+32+3·48=240.
* **A=32 only.** There are 16 Walsh magnitudes 128 and 960 magnitudes 64, all others zero. In particular b+c≤246. The section scan gives b<48, and A=0 forces c≥256. Thus A=32. The odd section weights are at least 48 and at least three are below 64. By the [projection argument](medium656lo.md) the volume K of the inactive section lies in the corresponding triple intersection of phase polar images. Enumerate all four-spaces in all such intersections. For every K the sum of 32, the four individual floors on the odd weights and the inactive sixth-part charge exceeds 246.
* **Full volume test.** The spectrum is again 1024 magnitudes 64 and zeros. Apply [the volume test](pencil672.md) with allowance 246, including the search for a volume V with V+Gᵢ+Gⱼ having at least two independent factors. The driver calls the original implementation for this branch. No possibility remains.

The counts are records in covers, so equivalent phases can occur more than once. The [transcript](p672ten_checks.txt) also includes P26 as a regression against the [earlier counts](medium672_checks.txt). P26 is excluded from the totals above. To reproduce, run `bash verify_p672ten.sh` with NumPy 2 and GNU C++17, leaving assertions enabled.
