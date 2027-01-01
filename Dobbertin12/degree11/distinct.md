# Rank four of weight 1280 excludes the internal cubic abc+def

Continue with [the two-triple bounds](elliptic_pair.md). It remains to exclude distinct images of positive common dimension d of the two affine class maps. Write r=16/2^d. A class is q=(B,g,h) in the notation there. Use the representatives

    δ(u)+δ(v)+uᵀBv+y(g·u+h·v)+L·(u,v,y)+C.

The column L is quadratic or lower in the four index bits and C has odd weight. A cell has cost at least its least weight m for J everywhere and F on the six inactive indices. Any active F cell costs at least 24/7, and at least 92/7 at q=0. Where (g,h)≠0 we may alternatively take cost 8 by the parity bound p≥4. The total cost is at most 5808/7. We use the following cell data, also verified in [check_distinct.py](check_distinct.py).

* At q=0 the unique minimum is 28 at L=C=0. Changing L adds at least 24. Changing C alone adds 72.
* At a rank-one class q=(αβᵀ,0,0) the minimum 36 requires L·(u,v,y)=α·u+β·v and C=1. Changing C alone adds 56. Any nonoptimal L adds at least eight, and an addition of eight requires C=0. At most two L have minimum 44. Each L has minimum 36,44,52,60 or 64 over the constants.
* A matrix of rank at least two with g=h=0 gives m≥44. If (g,h)≠0 then m≥40. At m=40 at most two L attain the minimum and each specifies a unique C.

The baseline 16·36+6·36+10·24/7 leaves 24/7 spare. If neither image contains zero then every J class must be rank one with optimal corrections at every index, contrary to odd weight of C. Exactly one image must therefore contain zero since the images are distinct parallel flats.

## Only the F image contains zero

Let n be the number of its zero-class cells at inactive indices. The allowance over the revised baseline is

    24/7 + 8n − (68/7)(r−n).

By [the index counts](elliptic4.md) this is negative for d=1 and at most 136/7 otherwise. Any nonzero (g,h) in J adds at least 8·4 since these coefficients are affine. Any occurrence of B having rank at least two then adds at least 4·8, by applying the quadratic minimum weight to a nonzero minor. Thus all J classes are rank one.

An affine space of rank-one three-by-three matrices has dimension at most two. If some difference has rank two, each matrix and its translate by that difference have rank one. The column and row spaces of both are in the respective two-spaces of the difference. In this two-by-two block, the rank-one matrices summing in pairs to a fixed invertible matrix number six (reduce that matrix to the identity and take products of vectors whose dot product is one). If all differences have rank one or zero, the matrices share a left or a right factor, giving an affine subspace avoiding zero in three bits.

Thus d=2. The vector of optimal linear corrections is an arbitrary function of two affine coordinates, hence quadratic or lower. Any disagreement by L on J would cost at least 4·8 extra. With no disagreement, odd parity costs a further 56. Both are impossible.

## Only the J image contains zero

Now the revised allowance is 24/7+8r, at most 472/7. Suppose (g,h) varies. In both maps at least eight indices have (g,h)≠0. This uses at least 8·4 in J and 8·4 in F since even at active indices the extra is 8−24/7>4. Hence d=1. All J cells must attain their minima by the four-unit weight spacing. In particular L=C=0 throughout the zero class and the other class must have m=40. On that other parallel hyperplane L is affine since it was identically zero on the first. It takes at most two values by optimality. Each occurs an even number of times and determines C, a contradiction. If (g,h) is constant, it is zero on J and must also be zero on F since otherwise F adds at least 6·4+10·(8−24/7)>472/7.

Any J matrix of rank at least two costs at least 4·8 extra by a minor. For d≥3 this already exceeds the allowance. For d=2 it leaves at most 24/7, so each J cell is optimal. For d=1 such a matrix occurs eight times, leaving at most the same spare. In both cases the optimal constant is fixed on each repeated class by [the previous calculation](elliptic_pair.md), an impossibility. Thus every nonzero J matrix has rank one. They share a factor by linearity, so d≤3.

For d=2,3 any nonzero deviation from the vector of optimal linear corrections occurs on at least four or two positions respectively, since the degree is at most d. The allowance is 32+24/7 or 16+24/7, respectively. Hence either there is no such deviation (and a constant flip costs at least 56), or the deviations number exactly four or two and all cost eight by the weight spacing. Each of the latter flips the optimal constant to zero. The resulting C has even weight, again impossible.

## The one-dimensional image

Write b for the indicator of the nonzero J matrix. Its optimal L is an affine function of b. The deviation D from that L has degree at most two. We prove D=0. If D is nonzero on b=0 it is nonzero at least twice there and at least four times overall. This costs at least 2·24+2·8=64. Hence equality is necessary by the allowance and four-unit spacing. The four exceptional points form an affine plane, and D is constant nonzero there by the quadratic minimum weight. On each half of that plane the same minimizing constant is used twice. All other constants are optimal. This violates odd parity.

Otherwise D is affine on b=1. If nonzero there, the support has size at least four. When there is just one nonzero value repeated four times, its minimum surcharge is eight or sixteen (higher costs fail). In these two cases changing one of the four minimizing constants costs respectively 40 or 24 extra, since the two weights sum to 128. Any other constant flip costs at least 56. Thus odd parity is unaffordable. If D takes at least four distinct values there, each twice or less, either four values occur twice or eight occur once. With eight values there are at least two nonzero values costing at least sixteen in addition to at least five others costing eight, already too much. With four values each twice, at most two nonzero ones cost eight apiece and a third costs at least sixteen, giving at least 64 in total, and equality forces even parity. If D is nonzero everywhere on b=1 with at most two distinct values, the only affordable costs are eight on each of eight points and the same parity contradiction applies.

Consequently D=0. Odd weight of C then requires a cost of at least 56, leaving at most 80/7 extra. Both classes of F must be rank one since a higher rank would cost at least 2·8 on inactive indices. Its optimal L is affine, and the actual L is affine since the J vector is affine and the two differ by an affine vector. Thus the F deviation vector is affine and vanishes at at least five of the six inactive indices, since two errors would cost sixteen. Every five inactive indices span the affine four-space (a hyperplane contains at most four by the index counts). So the deviation vanishes identically. On an active index the selected Walsh magnitude 7/16 is now at internal frequency zero, costing an additional (32/7)(18·7/16−1)>31 by the shared-frequency estimate in [elliptic_pair.md](elliptic_pair.md). This exceeds the remaining allowance, completing the exclusion.
