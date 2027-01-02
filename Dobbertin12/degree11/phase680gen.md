# A common phase enumeration for four cross ranks

Write x,y for triples, z for four bits and u for a bit, occupying positions 0–2, 3–5, 6–9 and 10 respectively. Number the coordinates of each block from one. Let δ be the indicator of a zero triple. For k between zero and three put

    Q(z) = z₁z₂+z₃z₄,                 Mₖ(x,y) = Σ_{i=1}^k xᵢ yᵢ,
    T_L = δ(x)+δ(y)+u(Q+Mₖ+L),

where L is any affine function of x,y. For k=1 the weight-680 model takes L=1+x₁+y₁.

**Result.** For each k one enumeration covers the odd phases of the entire family T_L. The [generator](gen680.cpp) and the independent [fixed-point count](burnside680.py) agree on the number of orbits under the transformations below. This extends the [rank-zero calculation](phase664gen.md).

| k | Order of row kernel | Classes of one row list | Coupling orbits | Phase orbits |
|---:|---:|---:|---:|---:|
| 0 | 168 | 66 | 33 | 66,840 |
| 1 | 24 | 276 | 193 | 2,215,742 |
| 2 | 4 | 1,216 | 426 | 11,746,768 |
| 3 | 1 | 4,096 | 194 | 6,429,676 |

## Why the same lists work at several weights

In the [phase reduction](phase576.md), the odd phase has the cubic part of T_L. Fix a reference T₀ with L=0 and write the phase as T₀+g modulo affine functions. Here g varies over every homogeneous quadratic, since uL has degree at most two. At rank one the reference may instead use L=1+x₁+y₁. Both choices are invariant under the following affine changes.

* On each triple take the kernel K fixing its first k coordinate forms individually. On the first k forms of the two triples take simultaneous changes A and its inverse transpose for A in GL(k,2), leaving the other forms fixed. Also allow interchange of x,y. These maps preserve both Mₖ and δ(x)+δ(y).
* Use all 720 symplectic substitutions S on z, lifted to z ↦ Sz+t preserving Q. Indeed Q(Sz)+Q(z) is linear and the nonsingular polar gives a unique t cancelling that linear term. A constant difference one is impossible since Q is unbalanced.
* Use z ↦ z+c(u+1) for every c. At u=1 these substitutions fix z.

A change of the triples may send L to a different affine function. It preserves the weight of T_L, and it keeps the u=0 section unchanged. Consequently any necessary comparison valid uniformly for L at a given weight, in particular one using the inactive flats in u=0 and a uniform bound on the budget, may be applied to just the representative phases. A test depending on a specific L would have to track its transformed value.

Translation of the odd half independently of the even half permits addition of contractions of the cubic part to g. The eleven contractions are independent. Six have distinct pivots in the pairs internal to x or y, with possible additional terms in uy or ux. Four have pivots uzᵢ, and the last is Q+Mₖ with pivot z₁z₂. Use the unique representative with all these pivots zero. The quotient has dimension 44. Its coordinates are 24 coefficients of xz,yz and 20 other coefficients in xy, xu, yu and zz. A mask places the coefficient of a product of bits i>j at position i(i−1)/2+j.

## Coupling and residual orbits

Regard the xz and yz couplings as two ordered lists of three four-bit covectors. For each of the 4,096 possible lists the code finds its least encoding under K. The two copies of K form a normal subgroup of the triple group. After passing to ordered pairs of list classes, the remaining action comes from the simultaneous GL(k,2), interchange and the symplectic group. On each orbit the code checks that its size times its stabilizer order equals 2·720·|GL(k,2)|, using order one at k=0.

Each projected stabilizer lifts to a stabilizer of the two actual lists by applying suitable kernel elements to their images. These elements exist by the definition of the list classes. The code lifts a generating set and includes generators of both kernels fixing the lists. Generator sets are verified by finite closure. If the two kernel stabilizers have orders a,b, each class pair in the projected orbit accounts for |K|²/(ab) couplings, since interchange preserves the product. Summing gives exactly 2²⁴ at each rank.

The lifted stabilizers act on the remaining 20 coefficients by substitution followed by contraction reduction. These maps create no internal x or y pairs. Eliminating the pivot z₁z₂ requires adding Q+Mₖ. The elementary shears of z add columns of the coupling matrices to the xu,yu coefficients. Any extra uz terms disappear by the four z contractions. Traversing all 2²⁰ residual masks at each coupling representative under these generators gives the reported phase lists.

## An independent count by Burnside's lemma

The group of linear parts is the direct product of the triple group and a group of order 720·16 on z,u. The former has order 2·|K|²·|GL(k,2)|. The [second program](burnside680.py) generates the two groups separately using elementary substitutions, simultaneous transvections, interchange, symplectic transvections and the four shears. It checks their orders and finds their conjugacy classes by conjugating with the involutory generators. The triple groups have 27, 20, 14 and 9 classes respectively, and the auxiliary group has 21.

For a pair of classes let A denote the action of the product representative on **all** 55 quadratic coefficients, and C the matrix with the eleven contractions as columns. The program checks preservation of their span. The number of fixed cosets is

    2^(55 − rank [C | A−I]).

Indeed the rank of A−I on the quotient is the displayed rank minus eleven. Weight the fixed counts by both class sizes and divide the sum by the product group order. This calculation uses neither the coupling orbits nor the pivot choices of the generator.

Run `bash verify_phase680gen.sh` here with GNU C++17 and Python 3. The script compares the traversals to the [transcript](phase680gen_checks.txt) and runs the independent count. For a single list, compile with `g++ -O3 -std=c++17 gen680.cpp -o gen680` and use, for example, `./gen680 1 > masks.txt`. Each line is one decimal mask g. These lists precede all Walsh and section tests.
