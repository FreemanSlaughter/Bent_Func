# A transverse seven-flat at weight 548

For the [unique model](model548.md), every affine seven-flat in eleven variables whose projection forgetting z is injective contains **at least 46 zeros of J**. This is sharp. Consequently whenever V is quartic or lower of weight 128 and H=V₀+V₁ is nonzero, the cost W counting ones of V at J=0 is at least 46. Indeed V then indicates an affine seven-flat by the Reed–Muller minimum-weight theorem. A noninjective projection would give H=0. The assertion is independent of the choice of X, M and q.

Write the ten coordinates of the model as e followed by y+parity(e)·1111. Direct evaluation by weight gives

    J=B+zL,   B=A+S+LQ,
    L=[wt e in {0,1,4,5}],  S=[wt e in {0,5,6}],
    A=[y=0],                Q=[wt y in {0,3,4}].

Let H indicate a projected affine seven-flat in ten bits. The original flat is the graph of an affine bit on H, extending to the ten-space. Thus the minimum count on graphs over H is exactly

    (128 + Σ H(1−L)(−1)^B − max |hat(HL(−1)^B)|)/2

with unnormalized transform, by optimizing the constant and slope of that bit.

The [checker](check_flat548.py) uses all affine seven-flats up to the following symmetries. Center e at 111111 and use the seven distinguished vectors consisting of the six units and their sum. Their only dependence is the full sum. The set S is the center and its translates by these seven vectors, and L consists of translates of the center by one or two distinct vectors. Thus every permutation preserves both words. In y use the even vector of length five obtained by appending the bit sum. Permuting its entries preserves A,Q.

Give an affine flat by prescribing the value of a surjective three-bit linear map in the centered coordinates. Its e block is specified by seven three-bit images whose sum is zero. Its y block uses five columns on the even subspace. These are unique up to a common translation, so choose their sum to be zero. Sort each list under its permutation group and identify simultaneous changes of basis in the target. The checker retains the least first list, then the least second list under its stabilizer, then the least target value under the remaining stabilizer. For an independent count it restores the multiplicities of the column permutations and target basis changes, obtaining 1023·1022·1020·8 maps with prescribed values.

There are 50,781,720 projected flats in 2,724 orbits. The minimum is 46, attained on graphs over six of the orbits. Run the checker with Python and NumPy.
