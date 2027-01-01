# A cover of the quadratic phases at weight 664

For this step take

    T(x,y,z,u) = δ(x)+δ(y)+uQ(z),      Q(z)=z₁z₂+z₃z₄,

where δ indicates the zero triple. The variables x,y,z,u occupy bits 0–2, 3–5, 6–9 and 10. The [generator](gen664.cpp) produces **66,840 phase representatives** for this model. It performs no spectral filtering.

Use the [phase reduction](phase576.md). Write the odd phase as T+g up to an affine word, with g homogeneous quadratic. Translation of the odd half allows addition of contractions of the cubic top of T. These span the six pairs internal to the two triples, the four pairs uzᵢ, and Q. Choose the representative with those first ten coefficients and the z₁z₂ coefficient zero. The remaining 44 bits consist of

* two three by four matrices Nₓ,Nᵧ coupling x,y to z, using 24 bits,
* nine xy, six xu,yu and five zz coefficients, using 20 bits.

The symmetries used are the two general linear groups on the triples, their interchange, symplectic transformations on z, and z ↦ z+c(u+1) for every four-vector c. Each preserves T, taking affine lifts of the symplectic maps. Indeed Q(Sz)+Q(z) is linear, so a unique shift t makes Q(Sz+t)+Q(z) constant. This constant vanishes, since Q is unbalanced and Sz+t permutes the points. The final shears leave z unchanged at u=1. These maps therefore act on g by their linear parts modulo the contraction space.

## Two orbit calculations

Under its triple group a coupling matrix is determined up to equivalence by its row space. There are 1+15+35+15=66 subspaces of dimension at most three in four dimensions. The 720 symplectic transformations and the interchange give 33 orbits on the 4,356 ordered pairs of subspaces. The generator chooses the first pair in each orbit and takes a greedy basis with zero padding on each side. It checks each orbit size against its stabilizer order. If the two ordered row lists have stabilizer orders a,b in their triple groups, there are (168/a)(168/b) matrices over each pair in the orbit. Summing gives all 2²⁴ coupling choices.

At a chosen pair the stabilizer of the matrices projects onto the subspace-pair stabilizer. Every element lifts by changing each row basis through a triple group, since its row spaces match the targets. The kernel is the product of the two individual row-list stabilizers. The code computes generating sets by finite closure, lifts generators of the image by testing the 168 triple changes, and adjoins both kernel generating sets. The four elementary shears act by translations on the xu,yu entries by the corresponding columns of Nₓ,Nᵧ. Their other changes are zero modulo contractions. This gives the complete residual action of the stated symmetries.

Breadth-first traversal on the 2²⁰ residual masks at each of the 33 representatives prints one mask per orbit. A mask encodes a pair of bit indices i>j at position i(i−1)/2+j. The count concerns the group just described. No claim of inequivalence under larger groups is needed.

Run `g++ -std=c++17 -O3 gen664.cpp -o gen664` and `./gen664 > masks.txt`. Each line on standard output is one decimal g. The [counts](phase664gen_checks.txt) on standard error start with the two subspaces encoded as bit sets on the sixteen four-bit covectors.
