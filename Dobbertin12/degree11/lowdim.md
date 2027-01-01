# Four more classes from the unused internal coordinates

Use the notation of [the cubic classification](cubic9.md). We exclude classes 9, 11, 12 and 47 by exploiting the canonical forms of the quadratic corrections on the coordinates absent from the cubic part. This argument does not impose restrictions on the linear corrections.

Write the nine internal coordinates as v,u where v has d coordinates supporting the cubic A and u has 9−d coordinates. Here d is six for class 11 and seven for the others. As before, the indices of the four cells are 0,1,2,3 under bitwise addition. The available cost is

    112(w+h)+E₁+E₂+E₃ ≤ 106240.

Here w counts J on all cells, h counts F on cell zero and Eᵢ is the sum of 324−X² on the active F cell i.

## Individual cells

In each F or J cell, let 2g be the polar rank of the pure quadratic part in u. Split off these g pairs and complete their products, using linear forms in v, to clear their mixed terms. The coefficients in v of the remaining 9−d−2g coordinates of u span a space W of dimension r. A linear change in the remaining u puts the exponent in the form

    A(v) + Q(v) + ∑ uᵢ bᵢ(v) + ∑ uⱼ uⱼ₊₁

up to affine terms, where bᵢ range over a basis of W and the second sum denotes the g pairs. Only Q modulo contractions of A and W∧V* matters. Here V* denotes the dual space of the v coordinates. Indeed internal translations realize the first equivalence, and adding linear forms in v to the unpaired u coordinates realizes the second. Each equivalence preserves the weights available with affine corrections. It also preserves the applicability of the energy estimates by transporting the entire cell, including X. For use on an active cell the affine part may be removed by multiplying X and the exponent sign by a common signed character, which preserves P on this cell.

The check enumerates each W using reduced binary row bases and each remaining quadratic class using Gaussian elimination. For each representative we find the least weight over affine corrections by its Walsh peak. For E we use inequalities (2)–(4) of [cubic9.md](cubic9.md), including the Gram-matrix bound. If the complementary three-form vanishes, omit the term d+1 in the affine dimension bound there, allowing even P=0. We also use a Fourier threshold estimate as in [the split cubic](split6.md). Let f be the sign of the representative. Select any frequencies of Walsh magnitude at least t and let G be the sum of the corresponding characters with the respective Walsh signs. Since 18−fX is nonnegative,

    max(fG) ∑(18−fX) ≥ ∑ G(18f−X) ≥ ∑selected (18 |Walsh(f)|−1024).

We use thresholds 64,72,… up to the peak and take positive gains only. The further bound ∑(18−fX) ≥ 18·512−2∑|Walsh(f)| follows directly by the cell Fourier bound.

## A first joint test

For each type (g,r) retain the minimum weight and the least lower bound for E over its representatives. Try all types on the eight cells, applying the cost inequality to these lower bounds and using w≥512. The following necessary tests reduce the list.

* The pure u matrices in F and J are affine functions of the index with the same linear part. Therefore the number of zero matrices for either function cannot be three. If one such map is identically zero the other is constant.
* For any nonzero difference i, consider the four pairs at that difference across the two functions. In any pair where both g are zero the ranks r,r' are the actual ranks of the original mixed coefficient matrices. Hence the common mixed matrix difference has rank between |r−r'| and r+r'. These intervals must intersect.

The checker may sort the four J types since every permutation is affine on the two-bit index. Translate J indices independently and apply the linear part of the permutation to both functions. All the stated numerical tests are invariant.

The only survivors have every J cell of type (0,0), and all four F cells of the same type (0,r). In particular the mixed matrix of F is constant. For each such r the excess allowance below comes from subtracting from 106240 the three minimum energy estimates for that type, dividing by 112 with downward rounding, and subtracting the minimum F₀ weight and four minimum J weights.

| Class | r | Excess allowance | Unordered quadruples |
|---:|---:|---:|---:|
| 9 | 1 | 24 | 50 |
| 11 | 2 | 22 | 2646 |
| 12 | 0 | 40 | 997 |
| 12 | 1 | 18 | 25 |
| 47 | 0 | 19 | 1 |

## Simultaneous corrections

Take the four J quadratic corrections on v modulo contractions only, denoting the classes by z₀,z₁,z₂,z₃. Their sum is zero since the four corrections vary affinely with the index. Enumerate unordered quadruples obeying this relation and the excess allowance on the sum of their minimum weights. The counts are in the last column.

For each W, let π be reduction further modulo W∧V*. The common mixed matrix of F allows a single common choice of basis of u across all four cells. If Q₀ denotes its zero-cell correction modulo both equivalences, then its active corrections are

    Qᵢ = Q₀ + π(z₀+zᵢ).

This follows from the common linear part of the two maps of quadratic corrections. The three differences form the same multiset for any ordering of the quadruple because its sum is zero. For every Q₀, use the least weight on that class for h and the energy bounds at the three displayed corrections. Every combination exceeds the available cost.

Run the checks from the degree11 directory by compiling [check_lowdim.cpp](check_lowdim.cpp) with g++ -O3 -std=c++17 and passing the executable path to [check_lowdim.py](check_lowdim.py). The Python program reads orbits.txt, sends the representatives and moment matrices to the executable, and checks the joint bounds from its output.
