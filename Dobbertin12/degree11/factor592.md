# Excluding the factor model at 592

Take the first of the [two models at 592](nine632.md). Use x on three bits, u on one, y on six and p on one, in that order from the least significant bit.

    Y=y₁y₂+y₃y₄+y₅y₆,     T=x₁x₂x₃+uY.

Use q,B,C,b,c,j,z₀,z₁,e and the defects as in [the phase comparison at 576](phase576.md). The basic term 252 in d₀ now becomes 259. In particular

    d₀=259+3b/4+j/2+z₀ ≥260+3b/4,   e=4d₁≥144.

## A short phase cover

The [checker](check_factor592.py) drops affine terms of q and works modulo the contractions of the cubic top of T by independent translation on the odd half. This removes all x pairs, all products of u with y and the form Y. Thus the residual quadratic q+T has terms only of types

    xp, yp, xy, xu, pu, yy.

We describe the normalizations used by the routine shapes.

1. Use arbitrary linear changes on x, lifted affinely to fix the all-ones point. The xp term is either zero or x₁p. In the latter case shear p by a linear form on y to remove the entire x₁y row, allowing a change to the yy terms.
2. When yp is present, take its nonzero y row first. Reduce the other xy rows modulo that row by adding linear forms on x to p. This changes only terms still to be chosen or discarded. Use linear changes among the x bits other than x₁ when x₁p is present, and among all x bits otherwise. Thus the rows consist of the optional marked yp row and k further independent rows, followed by zeros.
3. The ordered independent rows W can be put into the positions in bases. A d-space in the six-dimensional symplectic covector space of Y has a basis of r symplectic pairs and d−2r radical vectors, with d−r≤3. Such a basis extends to symplectic coordinates by completing the isotropic vectors in the orthogonal complement of the pairs. If the marked vector is in the radical choose it as a radical basis member. Otherwise take it as the first vector of a pair. These are exactly the choices of bases up to the permitted row operations. Each symplectic change on y lifts to an affine symmetry of Y since quadratics with the same nonsingular polar and the same weight differ by translation.
4. Shift y by (1+u) times a constant vector. This preserves T and permits independent removal of the u products with every variable having a row in W. If yp is absent, pu is free. When pu is present, adding linear forms on x to p removes all xu terms. Otherwise, if x₁p occurs, add u to p as needed to remove x₁u. Among the remaining x variables without rows, linear changes leave at most one product with u, taken on the first such variable.
5. For the yy form use the first fourteen quadratic monomials in order of increasing larger index and then smaller index, eliminating the fifteenth by Y. The routine mats visits all masks or an equivalent one. It takes orbits under symplectic transvections in vectors perpendicular to W, reducing by Y after each move. These maps fix the selected rows pointwise. Only orbit coverage is needed.

The covering counts grouped by xp and yp are as follows.

| xp | yp | Records |
|---|---|---:|
| absent | absent | 2967 |
| present | absent | 452 |
| absent | present | 12268 |
| present | present | 2148 |

## Comparisons

For the sum S of largest absolute Walsh coefficients of the phase sign, impose

    e ≤ S(1024+d₀/2)/32−128−4d₀.

Scan even d₀ from 260 to 698 as in the earlier proof. The checker verifies monotonicity and failure by the endpoint. For an unused p and phase magnitudes only 0 and 64 also use the [pair moment](typeii512.md), subtracting 40·35 from 8408 for the increased basic term. Thus scan even b with

    e ≤ min(880−3b,(7008−30b)/9),     e≥144.

For each nonzero x mask n fix the labels n·x and u with u the high bit, complementing the first label if needed to put T=0 on section zero. The four T polars are 0,X,Y,X+Y for a single pair X on the remaining x bits. Let m be the weight of B on section zero. Apply [the joint section test](phase576.md) for each bound on e to lower-bound each m. The same checker applies verbatim. Require b≥max m and 4b≥Σm since each inactive point at u=0 is counted four times.

Of 17835 records, 17627 pass the spectral test and just 13 survive the section tests. In every survivor b≤93, the free bit p is coupled to u alone, and the phase magnitudes are 0 and 64. Hence b+c≤293. Three cuts have all phase ranks six and four cuts have two ranks six and two ranks eight.

## Derivative contradiction

Apply the [coupled-direction argument](phase576last.md) with h the p direction. Let β be the part of b at u=1. On a stationary cut, meaning that the fourth part K of the inactive B section has zero contraction by h, write Eᵢ,Fᵢ for the quadratic polars of the section derivatives of B,C. As there, ΣFᵢ=X. The T weights at u=1 now sum to 464, so the bound there becomes

    β ≥ 140−256/2ᵗ.

Suppose m=0. Then K=0 and each C section costs at least 64. A mixed cut gives c≥312. In uniform rank six at most one Fᵢ is nonzero, since each costs at least 88 by [rigidity](last448.md), and 2·88+2·64>293. With E₀=0 the derivative bound uses t=3, yielding β≥108>93.

Thus every m≥32, b≥56 and c≤237. A stationary cut with m<64 has E₀=0 and all four C sections positive. Every partition of the Fᵢ into two pairs has one side of half-rank sum at most one. Indeed two half-ranks of at least two cost at least 2·96+2·32, one such with two further nonzero costs 96+2·64+32, and four nonzero cost at least 4·64. Hence the derivative bound with t=2 gives β≥76, impossible with b≥m+β and b≤93.

Consequently m<64 implies a nonzero contraction. For m=32 every C weight must be at least 64 by the [invariance test](class0.md) at rank six, and the individual comparison at rank eight. This contradicts c≤237. Hence every m≥48, b≥84 and c≤209. For m=48 every C weight must be at least 56 by the [two-factor argument](nine544five.md). Indeed at rank six two words below 56 each have at least two factors in their fourth parts. If their fourth parts sum to the divided square of the polar, the factors lie in its image with disjoint spans. They would divide the common nonzero cubic contraction, impossible. At rank eight the individual comparison suffices. Thus c≥224, another contradiction.

This proves m≥56 on all seven cuts, giving 4b≥392 even though b≤93. The factor model is excluded.

Run with Python 3.10 or later, NumPy 2 and GCC, assertions enabled.

    g++ -std=c++17 -O3 -fPIC -shared phase576bounds.cpp -o /tmp/factor592.so
    python3 check_factor592.py /tmp/factor592.so
