# The first weights of the ten-variable divided square

Write Q for a nonsingular quadratic on ten bits and C for the exterior divided square of its polar. In paired coordinates C is the sum of the ten products of two whole pairs. Let B be any Boolean function with fourth part C and no higher terms. We obtain the following computer-assisted result.

**Proposition.** The only weights through 268 are 232, 260, 264 and 268. At weight 232 there is one affine class. In suitable coordinates B is 1+σ₃+σ₄ and Q is σ₂ plus an affine word, where σᵢ is elementary symmetric on ten bits.

We also need a signed transform bound. Let r be the sign of Q and s its dual sign, so the unnormalized transform of r is 32s. Form

    D(a) = s(a) Σₓ B(x) r(x) (−1)^(a·x).

These coefficients are permuted by affine changes of variables or adding an affine function to Q. With (v)₊=max(v,0), the following table gives the maxima from the finite comparison. Record counts include repetitions.

| Weight | Records | max D | threshold p | max Σ(D−p)₊ |
|---:|---:|---:|---:|---:|
|232|2704|12|44|0|
|260|545988|80|32|48|
|264|906120|92|44|48|
|268|799724|96|44|156|

## Reduction to four sections

A symplectic splitting into eight and two coordinates gives four eight-bit sections. All have the same fourth and third parts. The sum over the two extra bits has quadratic part equal to the eight-bit polar. This follows by writing C=C₄+uvQ₄ in these coordinates. Conversely any four such sections define an allowed word. The sum condition removes precisely the unwanted terms containing both u,v. Each section weight is two modulo four by the [eight-bit calculation](quartic8.md).

A word of weight at most 268 admits a splitting with a section of weight at most 62. Otherwise all sections in every splitting weigh at least 66. Every affine hyperplane is a union of two such sections by completing its defining covector to a symplectic pair. Thus each half weighs at least 132, forcing the total w into [264,268] and each nonconstant Walsh coefficient of the sign to have magnitude at most eight. This contradicts Parseval since 4w(1024−w)>1023·64.

## Finite coverage

The [verifier](check_quartic10.cpp) shares the normal forms and scan of [check_quartic8.cpp](check_quartic8.cpp), with a replacement callback after the derivative tests. The same affine changes on the eight coordinates act on all four sections. They preserve the common-cubic property and the prescribed polar of their sum. Of the original 12535+11584 candidate parameter sets, 21891 contain a word of weight at most 62. In each set the function scan lists every correction through a given cutoff. Sort the four weights. All permutations of the four positions are affine on two bits, so this loses nothing.

If the lightest available word in the set weighs l, the third section weighs at most (268−2l)/2. Enumerate three entries in this range with repetition, the first at most 62, pruning by the remaining weight. The required fourth polar is the xor of their three polars and that of Q₄. This leaves only the 256 linear terms and a constant. For a fixed polar the Walsh transform on eight bits is obtained by a four-term transform of four six-bit tables from the earlier scan, with shifts given by the mixed terms in that polar. Trying all shifts by the last six bits and the four relative sign patterns accounts for all 256 choices. Try both signs of the constant, including the possible fourth weight 130 at the upper endpoint.

For the last two columns of the table, bsign forms the eight-bit version of D by subtracting the transform of the sign of B+Q₄ from that of Q₄, dividing by two and multiplying by the dual sign of Q₄. Adding Q₄ toggles the paired quadratic on the six coordinates and the product of the other two bits. To combine the four sections the kernel on the last pair is the Walsh matrix signed on its rows and columns by the sign of uv. Its rows have exactly one minus, in all four possible positions. The program uses these four sums in hi.

## Identifying the minimum word

At 232 the complete list of sorted section weights, for every symplectic splitting, is

    (46,46,46,94), (46,46,66,74), (46,46,70,70),
    (54,58,58,62), (58,58,58,58).

Every splitting has a section of weight at most 58 here. For any two covectors paired to one by the inverse polar, the three Walsh magnitudes of the sign at them and their sum are obtained by doubling the three absolute differences between the weights of opposite halves of the quartet. The possibilities are (96,96,96), (96,16,16), (96,0,0), (16,16,0) and (0,0,0), up to order. By Parseval the vectors of magnitude 96 cannot all be pairwise orthogonal. A totally isotropic space has at most 31 nonzero vectors and 31·96²+992·16²<4·232·792. Thus a splitting of the first kind exists.

Put the three minimum sections at 00,01,10. They coincide by the [fixed cubic table](quartic8.md). Use the [eight-bit symmetric form](sym1024.md) to write the common section as B₈=1+σ₃+σ₄ with Q₄=σ₂ up to affine terms. The fourth section is B₈+σ₂+ℓ for affine ℓ. Weight 94 forces ℓ to have zero constant and slope of weight 0,7 or 8, by summing the sign over the 256 inputs. These choices are equivalent. The transvections in a coordinate direction or the all-ones direction for the polar of σ₂ preserve B₈ and change σ₂ by the corresponding pairing, of weight seven or eight as a covector. Indeed the first toggles one bit only when the weight of the other seven is odd and the second complements only odd-weight words.

Take ℓ of slope the all-ones vector. This is exactly the ten-bit form in the proposition under the substitution of x+(u+v)·1 for the first eight bits and u,v for the last two. Checking the nine possible weights of x proves the identity and the polar assertion.

## Separation from quadratic perturbations

For a minimum B and a nonzero word L of degree at most two,

    wt(B+L) ≥ 300, with equality only for wt L=256.

For an affine L use the spectrum above. In symmetric coordinates the 66 large nonzero frequencies are the pairwise sums of the twelve points 0, the ten coordinate vectors and the all-ones vector. Direct summation gives magnitudes 96 at weights 1,2,9,10. These points have just one affine dependence, on all twelve. In a linear subspace of dimension d≤6 at most d(d+1)/2 large frequencies occur. Group the points by cosets of the subspace. Taking one base point per coset, the differences to that base are independent unless all twelve participate in a relation, requiring at least six differences. In this exceptional case the number of differences is at most d+1, and every coset used must have even size. With six or seven differences among twelve points there is at most one group of size four and the rest have size two. The same bound follows. In the independent case use convexity of the binomial coefficient.

For L of rank d=2,4,6 and weight below 512 the transform of its sign has normalized magnitude 2^(−d/2) on a linear d-space. With m=d(d+1)/2 we get

    |Σ (−1)^(B+L)| ≤ [560+96m+16(2^d−1−m)]/2^(d/2).

This gives respective weight floors 300,312,309. For all remaining nonaffine cases use

    wt(B+L) = wt L − 232 + 2 wt((1+L)B).

On a symplectic space with at least four pairs the exterior map P ↦ Γ(Q)P on two-forms is injective. For a mixed entry read it off with two other complete pairs. On the paired entries the coefficients on triples are sums of the corresponding three entries, determining them uniquely. Thus the product word has degree six and weight at least sixteen. This suffices when wt L≥512.

For ranks eight and ten its top also survives every hyperplane restriction. There Q has rank eight and L restricts with rank at least six. Inside the hyperplane take a nonsingular eight-space for Q, where L still has positive rank, and apply injectivity. Thus the product support spans the affine ten-space. Its affine evaluation rows are independent and in the radical of the Gram matrix on all monomials through degree two by the full-degree rule. That Gram matrix has rank at least six, from the six quadratic monomials on the complementary four coordinates of any nonzero top coefficient. Hence the weight is at least 2·11+6=28 by the [moment argument](../spectral/zero.md). Since wt L≥480 the result follows.

## Eleven-bit consequence in degree eleven

Any eleven-bit quartic with this top on ten coordinates has the form B(x)+zL(x), with L quadratic or lower. Write w for its weight. Splitting along any graph z=ℓ(x) of an affine word gives two ten-bit sections. Their weights have sum w and their difference, up to sign, is the Walsh coefficient of L(x)(−1)^B(x) at the slope of ℓ.

If L is nonzero the maximum absolute difference is at least √wt L ≥16 by Parseval. If any transverse section weighs 232 then w≥532 by separation. Otherwise each section weighs at least 260 and w≥536. In particular

* Below 532 the only possibilities are 464,520,528, all independent of z.
* At 532 there is a transverse pair of weights 232 and 300, with wt L=256.
* At 536, if no section weighs 232 and L is nonzero, then wt L=256 and a pair has weights 260 and 276.

This applies to J for all three [rank-ten parity weights](allranks.md). If w=464 then J has the symmetric form and F differs from it by a quadratic or lower word. Here z denotes the radical direction of the polar form, even when T itself varies in that direction.
