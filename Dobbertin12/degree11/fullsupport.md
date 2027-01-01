# Removing all ten cubics of support dimension eight or nine

Use [the cubic classification](cubic9.md) and the same zero-based IDs. In particular the three active cells have energies Eᵢ, each a multiple of 128. Write R=(Z−r−4J)/8 modulo two. On each odd cell j let wⱼ count J, and bⱼ count R outside J. Such a point has |Z−r|=8. Including the origin charge already subtracted in the previous argument gives

    112 h + ∑ Eᵢ + ∑ (112 wⱼ + 192 bⱼ) ≤ 106240.                 (1)

## Quadratic correction orbits

For a fixed cubic A take the quotient of the 36-dimensional space of quadratic parts by the space of contractions of A. It has dimension 36 minus the support dimension. For a correction q, write m(q) for the minimum weight after affine addition and e(q) for a lower bound on active energy. Compute these as in [cubic9.md](cubic9.md), equations (2)–(4), also applying the Walsh threshold inequality of [lowdim.md](lowdim.md). For the support moments one can translate P by the all-ones vector. The moment on a monomial I of the translated support is then exactly the polynomial coefficient complementary to I, as is seen by summing P on the flat with coordinates I zero. This is the convention in the matrix generators. Translation preserves evaluation-space dimensions.

A linear substitution M preserving the cubic term acts **affinely** on the quotient. It sends q to the quadratic part of (A+q)∘M. The constant term in this action is the quadratic part of A∘M. Translations account for contractions, and affine summands permute and sign the Walsh coefficients. Thus m is constant on each orbit. An energy bound proved in one representative is valid on the whole orbit by transporting the cell. To remove a linear term from an active exponent, multiply the corresponding array X and its exponent sign by the same character. This preserves energy, P, and the Fourier grid up to a frequency permutation.

[stabilizers.txt](stabilizers.txt) gives three matrices for each ID, one matrix per row, by the images of the nine binary unit masks. They were obtained by composing stabilizers from the orbit search. No assumption about generating the entire stabilizer is needed. [correction.hpp](correction.hpp) verifies invertibility on all 512 vectors, computes every cubic coefficient by Boolean inversion, and constructs the affine quotient action. [check_correction.cpp](check_correction.cpp) traverses the orbits with a bit for every point and checks the total cardinality. It uses [correction_data.py](correction_data.py) and [energy.hpp](energy.hpp) for the moment and energy calculations.

## Coupling three corrections

Choose i with least Eᵢ, then the cheaper of the two pairs of odd cells at difference i, measuring each cell by its whole charge in (1). Write x,y for the two J corrections and z for the inactive F correction. As the quadratic corrections vary affinely with the index and F+J is quadratic, the selected active correction is v=x+y+z. Necessarily

    3 e(v) + 112(2m(x)+2m(y)+m(z)) ≤ 106240.                    (2)

Sort only the two odd weights. For each permitted triple of weights using the global minimum e, choose any one of x,y,z to run over orbit representatives, with the other two running over all points of their weights. The code minimizes the number of triples this way. The affine action commutes with addition of three points, so a simultaneous substitution places the chosen point in the list without changing the problem. The counts below give the number of comparisons made by the algorithm.

| ID | Orbits | Minimum m | Minimum e | Triples | Passing (2) |
|---:|---:|---:|---:|---:|---:|
| 8 | 366 | 144 | 7168 | 21 | 0 |
| 10 | 119 | 152 | 7552 | 0 | 0 |
| 19 | 6053 | 152 | 6912 | 1 | 0 |
| 62 | 94 | 148 | 8832 | 0 | 0 |
| 6 | 1546 | 144 | 5888 | 8592 | 4 |
| 7 | 213 | 136 | 4736 | 60438 | 81 |
| 13 | 586 | 144 | 6272 | 95 | 0 |
| 15 | 4394 | 152 | 5120 | 8240 | 0 |
| 16 | 553 | 144 | 5504 | 3105 | 3 |
| 44 | 11620 | 152 | 5504 | 322 | 0 |

## The last 88 triples

Fix a selected odd cell with a seven-flat H disjoint from J. On each of the four parallel flats in the active cell F is quadratic. Match the odd flat to each such flat by translation. The restrictions of P and translated R sum to a quartic or lower, with top the divided square of the quadratic restriction of F. Indeed the order-four coefficients of X/8 and Z/8 agree modulo two by X+Z=C, and orders above four contribute zero. The expansion of the quadratic sign supplies the divided square. This argument also allows independent translations of the cells to choose representatives modulo contractions.

Let L be the sum over those four flats of the seven-bit bounds 0,0,8,16 at half-rank 0,1,2,3. They follow from the degree-four minimum and the six-bit moment bound. By the weight triangle inequality

    p + 4 bⱼ ≥ L,    p=wt(P) ≤ 2 floor(Eᵢ/448).

The last bound uses Eᵢ≥224p and p even by degree. For each allowed Eᵢ in steps of 128, [check_flats.py](check_flats.py) enumerates the odd affine choices of excess below 32 and charges at least 112·32 for all others. It tests the coordinate pairs of masks (128,256), additionally (1,256) and (2,256) for ID 7. For every such pair with an empty J slice, take the largest bound obtained on bⱼ. Minimize 112wⱼ+192bⱼ separately on the two selected cells and double their sum in (1), using 3Eᵢ and 112m(z) elsewhere. For IDs 6,7,16 the smallest excesses over the ceiling are respectively **3840, 256, 1408**. This excludes all ten IDs.
