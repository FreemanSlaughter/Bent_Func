# The rank-pair linear program: generator, sharper table, and limits

Continue the [sum and difference bounds at rank ten](r10pairs.md). That note ships certificates and a verifier but not the program that found them. This note supplies a generator, reproduces the published table, adds the row families that can be justified on the same local states, and records what each family buys. It also shows that the weight floors used there cannot be improved by coding theory alone.

Notation is that of r10pairs.md: t=wt T, w=wt J, T=q+ez, F=A+zM, J=B+zL, P is the common polar of M and L, i=rank(P)/2, and j=rank(P+Q)/2.

## Results

1. **Regression (computer-verified).** The linear program defined by the row function of [check_r10pairs.py](check_r10pairs.py) is rebuilt and solved by [r10lp_gen.py](r10lp_gen.py). In all 63 entries the optimum rounds to the published value, and the three published exclusions at t=992 and the row (5,5) are infeasible. New exact certificates extracted from the optimal bases pass the archive's own routine check_r10pairs.check with the same values.

2. **Sharper table (computer-verified, exact integer certificates).** With the rows of the next section, w is bounded as follows. Entries in bold improve the published table.

| i | j | 992 | 1024 | 1056 |
|---:|---:|---:|---:|---:|
| 0 | 5 | 652 | 640 | **668** |
| 1 | 4 | **704** | **652** | **720** |
| 1 | 5 | 652 | 656 | 692 |
| 2 | 3 | **760** | 640 | **784** |
| 2 | 4 | **692** | 640 | **732** |
| 2 | 5 | **632** | 636 | **676** |
| 3 | 2 | **808** | 644 | **844** |
| 3 | 3 | **736** | 648 | **780** |
| 3 | 4 | **680** | 648 | **724** |
| 3 | 5 | **620** | 644 | **664** |
| 4 | 1 | **872** | 720 | 912 |
| 4 | 2 | 764 | 724 | 808 |
| 4 | 3 | **708** | 728 | 752 |
| 4 | 4 | **656** | 724 | **700** |
| 4 | 5 | excluded | 672 | **628** |
| 5 | 0 | 948 | 748 | 984 |
| 5 | 1 | 828 | 768 | 872 |
| 5 | 2 | **716** | 800 | **760** |
| 5 | 3 | **644** | 756 | **704** |
| 5 | 4 | excluded | 676 | **616** |
| 5 | 5 | excluded | excluded | excluded |

   The column maxima over the cells that are still alive stay at 948, 800, and 984, all in the column i=5.

3. **No cell closes.** Against w≥580, and w≥584 in steps of eight for the fixed radical, every cell that was open stays open. The windows are listed at the end. The only change of a published window is the fixed radical at t=1056, which shrinks from 584–680 to 584–664.

4. **The floors are sharp (computer-verified).** The support estimates 8, 46, 66, and 232 for the tops Γ₂ on six, eight, and ten bits and Γ₃ on ten bits are attained by explicit words. No coding-theoretic improvement of these four floors exists. See the section on sharpness.

All weight floors inside the linear program are pure coding theory. They are lower bounds for the weight of any word with a given top form, and they are applied to words built from the digits of X and Z on both sides. No Walsh-condition exclusion of a specific J enters the program. The lower bounds w≥580 and 584, which hold only for the actual J, are used once, at the end, to read off the windows.

## Rows

The local states are those of r10pairs.md: a pair (x,y) of slice values at each of the 1024 positions a on the X side and on the Z side, with the labels q,f,g,m,u defined there. The rows of r10pairs.md are kept. The following are added. Each is an inequality between a sum over positions and a constant.

**Equalities.** The two Parseval sums Σ(X₀+sX₁)²+Σ(Z₀+sZ₁)²=1024² are identities by r10pairs.md, which uses them only as lower bounds. Each side has exactly 1024 positions. On both sides Σq equals wt q, which is 496 at t=1024 and t/2 otherwise. All of these are now used in both directions.

**Quadratic weights in both directions.** On the X side m=M and on the Z side m=L. Both have polar P, and q+m has polar P+Q. A quadratic or lower word on ten bits with polar half-rank k has weight 512 or 512±2^(9−k) for 1≤k≤4, weight 0, 512, or 1024 for k=0, and weight 496 or 528 for k=5, because a nondegenerate quadratic form in ten variables is never balanced. This is Dickson's classification of quadratic forms. The program uses the two-sided range, and in a branch the exact value.

**Cell floors.** Let H=h₀f+h₁u+h₂qm+b₀q+b₁m+c be a word of r10pairs.md with fourth part D=h₀Γ(Q)+h₁Γ(P)+h₂QP. For bits b,b′ the product H·1[q=b]·1[m=b′] has degree at most eight and eighth part DQP, with exterior multiplication. When DQP≠0 the support estimate of r10pairs.md with d=1 gives at least

    max(4, 2+ρ)

ones of H in the cell {q=b, m=b′}, where ρ is the rank of multiplication by DQP from one-forms to nine-forms. A level of q, of m, or of q+m is a union of two cells, so every level floor may be raised to twice the cell floor. As in r10pairs.md the verifier minimizes each floor over the 512 simultaneous normal forms of (Q,P) in the class (i,j). That enumeration rests on the [simultaneous normal form](twisted8.md) cited there, which I have not re-derived.

**Branching.** The four weights wt M, wt(q+M), wt L, wt(q+L) take the values listed above. A certificate for an entry is a list of leaves. Each leaf fixes some of the four weights and carries its own multipliers. The verifier checks every leaf and checks that every combination of the four weights agrees with some leaf on all the weights that leaf fixes. The entry is the largest leaf bound. A single leaf that fixes nothing is the root program.

## What each family buys

The generator solves nested programs (command ablate, floating point, no certificates). Column A is the program of r10pairs.md. B adds the Parseval equalities, C the exact counts and exact wt q on both sides, D the upper bounds on wt m and wt(q+m), E the cell floors. F is the best branch.

| cell | t | A | B, C, D | E | F |
|---|---:|---:|---:|---:|---:|
| (0,5) | 1056 | 693.79 | 693.79 | 693.79 | 670.50 |
| (1,4) | 1056 | 750.86 | 750.86 | 745.71 | 722.57 |
| (3,3) | 992 | 757.71 | 757.71 | 739.43 | 739.43 |
| (3,5) | 992 | 628.64 | 628.64 | 621.79 | 621.79 |
| (4,4) | 992 | 683.43 | 683.43 | 657.50 | 657.50 |
| (5,0) | 992 | 950.71 | 950.71 | 950.71 | 950.71 |
| (5,2) | 1024 | 802.18 | 802.18 | 802.18 | 802.18 |

The full table is in the [transcript](r10lp_checks.txt). In every one of the 54 live entries columns A, B, C, and D agree to three decimals. Thus the equalities and the upper weight bounds buy nothing. The cell floors account for every improvement of the root program, at most 26 and zero in the whole column t=1024 and in the row (5,0). Branching changes six entries, by up to 24, and improves five rounded values. Column A agrees with the optimum of the regression run in all entries, which is a consistency check of the two independent builds of the matrix.

## Sharpness of the floors

Let n be 6, 8, or 10. Let E be the space of words of F₂^(n+2) modulo the all-ones word. The classes of even weight form an n-space V, and the dot product induces a nondegenerate symplectic form ω on V. The classes of odd weight form an affine space over V. Call the weight of a class the smaller weight of its two words. In the coordinates v₁,…,vₙ of the representative with last entry zero, ω is the sum e₂ of all products xᵢxⱼ. Its divided powers are the elementary symmetric forms, Γ_k(e₂)=e_{2k}, since the number of perfect matchings of 2k points is odd.

[r10lp_sharp.py](r10lp_sharp.py) computes the algebraic normal forms of the following indicators.

| n | classes of weight | points | degree | top part | floor |
|---:|---|---:|---:|---|---:|
| 6 | 1 | 8 | 4 | e₄=Γ₂(ω) | 8 |
| 8 | 0 or 2 | 46 | 4 | e₄=Γ₂(ω) | 46 |
| 8 | 1 | 10 | 6 | e₆=Γ₃(ω) | 10 |
| 10 | 2 | 66 | 6 | e₆=Γ₃(ω) | 66 |
| 10 | 1 or 3 | 232 | 4 | e₄=Γ₂(ω) | 232 |
| 10 | 1 | 12 | 8 | e₈=Γ₄(ω) | 12 |

The last column is the support estimate of r10pairs.md. On ten bits the program also evaluates the archive's Gram routine on e₄, e₆, e₈ and finds 232, 66, 12. Hence the ten-bit quartic floor 232, the eight-bit floor 46, the six-bit floor 8, and the sextic floor 66 are the true minimum weights in their cosets. Products with free coordinates show the same for the floors 184=4·46 and 128=16·8 of rank-deficient Γ(R).

Consequence for the linear program. Replace the sextic floor 66 by a hypothetical larger value and solve the root program again (command floor66 of the generator, floating point, for orientation only).

| cell | t | 66 | 72 | 80 | 90 |
|---|---:|---:|---:|---:|---:|
| (0,5) | 992 | 654.9 | 641.0 | 622.4 | 599.2 |
| (2,5) | 992 | 632.6 | 622.1 | 608.1 | 590.6 |
| (3,5) | 992 | 621.8 | 611.3 | 597.3 | 579.6 |
| (5,0) | 992 | 950.7 | 938.3 | 921.7 | 901.0 |
| (5,3) | 992 | 644.0 | 617.0 | infeasible | infeasible |

The columns t=992 and 1056 lose between 1.7 and 2.3 per unit of this floor in the cells with i=5 or j=5. The column t=1024 does not move, except slightly in (5,3). Since the floor is attained, such a gain cannot come from coding theory. It would have to come from a statement about the actual words, for example that a specific digit word of X on one level of q+M is not within a stated distance of the 66-point configuration above.

## Windows

Lower bounds: w≥580 for a varying radical and w≥584 in steps of eight for the fixed radical, from the [guide](progress640.md). The fixed radical is the cell (0,5): L=0 forces P=0, and conversely r10pairs.md shows that P=0 forces L=0, an argument that only needs the first row to stay below 696. There w is divisible by eight. The cells (4,5), (5,4), and (5,5) are excluded in the archive for every t ([r10joint.md](r10joint.md), [r10last.md](r10last.md), [r10b45.md](r10b45.md), [r10b54.md](r10b54.md), [r10b54end.md](r10b54end.md)). The fixed radical at t=1024 is closed in the archive. Remaining values of w, in steps of four except in the first row:

| i | j | 992 | 1024 | 1056 |
|---:|---:|---|---|---|
| 0 | 5 | 584–648 | closed (archive) | 584–664 |
| 1 | 4 | 580–704 | 580–652 | 580–720 |
| 1 | 5 | 580–652 | 580–656 | 580–692 |
| 2 | 3 | 580–760 | 580–640 | 580–784 |
| 2 | 4 | 580–692 | 580–640 | 580–732 |
| 2 | 5 | 580–632 | 580–636 | 580–676 |
| 3 | 2 | 580–808 | 580–644 | 580–844 |
| 3 | 3 | 580–736 | 580–648 | 580–780 |
| 3 | 4 | 580–680 | 580–648 | 580–724 |
| 3 | 5 | 580–620 | 580–644 | 580–664 |
| 4 | 1 | 580–872 | 580–720 | 580–912 |
| 4 | 2 | 580–764 | 580–724 | 580–808 |
| 4 | 3 | 580–708 | 580–728 | 580–752 |
| 4 | 4 | 580–656 | 580–724 | 580–700 |
| 5 | 0 | 580–948 | 580–748 | 580–984 |
| 5 | 1 | 580–828 | 580–768 | 580–872 |
| 5 | 2 | 580–716 | 580–800 | 580–760 |
| 5 | 3 | 580–644 | 580–756 | 580–704 |

No cell is closed by this note. The narrowest window is (3,5) at t=992, with eleven values.

## Verification

    bash verify_r10lp.sh          # standard library only, about three seconds
    bash verify_r10lp.sh --gen    # also the generator, about two and a half minutes

The first command runs check_r10pairs.py, then [r10lp_check.py](r10lp_check.py) on [r10lp.json](r10lp.json), its self test, and r10lp_sharp.py. The [recorded transcript](r10lp_checks.txt) also contains the run of `python3 r10lp_gen.py table`, which regenerates r10lp.json byte for byte in about two minutes. The generator needs numpy, scipy, and highspy. The verifiers do not.

r10lp_check.py imports the normal forms, the Gram routine, and the state list from check_r10pairs.py and recomputes everything else. For each leaf it forms the integer combination of rows and checks at every local state that the combined coefficient is at least the scale times the number of J ones of a Z state and at least zero at an X state. The bound is the combined right side divided by the scale, rounded down to a multiple of four, which is legitimate since an eleven-variable quartic has weight divisible by four. A zero scale with negative right side proves that a leaf is empty.

The self test checks the two Fourier rows on random data by brute force and feeds twelve corrupted certificates to the checker: a dropped multiplier, a doubled scale, a missing leaf, and a forged weight. All twelve are rejected.

The generator extracts the multipliers by solving the optimal basis system in exact rational arithmetic. The solver output is not trusted anywhere. Each certified value agrees with the floating-point optimum to 10⁻⁵, so no entry can be improved by a better dual solution of the same program.
