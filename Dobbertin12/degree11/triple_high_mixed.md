# A single triple, one mixed direction and an F matrix of rank at least two

Continue with [the mixed matrix notation](mixed.md). Suppose both pure u matrices vanish, the J matrices are zero on one index hyperplane and a fixed rank-one product on the other, and the J cells of zero matrix are all δ(v). We exclude every case in which an F matrix has rank at least two. The argument uses only the costs in [mixed.md](mixed.md) and [triple.md](triple.md).

The odd weight is at least 448. Indeed the minimum is initially 8·16+8·32=384. On the rank-one side write the matrix as αβ. The linear coefficients there are affine because they vanish on the other side. To attain weight 32 the u coefficient must be β and the v coefficient a multiple of α, with that multiplier equal to the constant term. A failure of either linear condition occurs at least four times and costs at least sixteen more points per failure. Otherwise the multiplier is affine on three bits and at least one constant term is wrong by odd parity, costing 64 more points.

Consequently at most 5808−7·448=2672 remains for F. When Ω is high, the eight actual δ cells each incur the additional parity charge 48 on J, leaving at most 2288. This charge is disjoint from the increase in J weight because it counts parity ones off its support.

The F matrices differ by a rank-one matrix. Their ranks, in increasing order, are therefore 1,2 or 2,2 or 2,3 or 3,3. Call a cell a match when its active parity has zero quartic part. A nonmatch at rank at least two costs at least 112.

## Both ranks at least two

The six inactive cells cost at least 6·336=2016. For low Ω all ten active cells are nonmatches, already impossible. For high Ω at most 272 remains, so there must be at least eight matches. Each index hyperplane has four or six active indices, so matches occur on both sides. The matching matrices have equal second exterior powers, since Ω+∧²M+abc·y vanishes. A rank-three matrix is determined by this exterior power, and rank two and rank three have different exterior ranks. Since the matrices are distinct, both ranks must be two.

Now the matching signs have the same u coefficient and the same mixed row and column spaces. By the shared-frequency estimate of [mixed.md](mixed.md), for z=8,9,10 matches the additional deficit charge is at least 112(z−5)≥336. This exceeds 272.

## Ranks one and two

Let n=2 or 4 count the inactive indices on the rank-one side. Charge 224n+336(6−n) on inactive cells and 32(8−n) on the active rank-one cells. This is 1984 for n=2 and 1696 for n=4.

For low Ω additionally charge 112(2+n) for the active rank-two cells, leaving 240 or 304 respectively. On the rank-one cells there is also the bound

    min { 96(8−n−i)+θ(i) : 0≤i≤8−n },

where θ is defined in [mixed.md](mixed.md). Its values for n=2,4 are 320,128 respectively. Thus n=2 fails. For high Ω additionally charge 96(8−n) for the rank-one nonmatches. This leaves −272 or 208 respectively from 2288, so again n=4 is necessary.

On this last side the four inactive indices are an affine basis. Write the mixed product as α'β'. Call a linear vector optimal when y=β' and the v coefficient lies in the span of α'. Each inactive nonoptimal vector adds at least 112. Each active optimal vector adds at least 224 over its charge of 32 because its sign has zero-frequency magnitude 1/2, so the zero-frequency charge is 544−9·32=256. This is in addition to the 96 parity charge where used.

With at least two nonoptimal inactive vectors the cost increases by at least 224. In the low case this combines with the separate bound 128 to exceed 304, and in the high case 224 already exceeds 208. Otherwise choose three optimal inactive vectors. The F linear vector is affine on this side because its difference from the J vector is affine. Hence the sum of the three indices has optimal linear vector too, and is active since the inactive set contains no affine plane. With exactly one nonoptimal inactive vector this costs at least 112+224=336 extra. With none, all four active vectors are optimal. In both comparisons the zero-frequency charge replaces the θ estimate, avoiding any double counting. This finishes the exclusion.
