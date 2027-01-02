# Disjoint triples at weight 672

**Result.** Exactly 24 affine classes of eleven-bit cubic words of weight 672 have a lightest ten-bit section of weight 224 of disjoint-triples type. Their essential dimensions are eight (eight classes), nine (nine), ten (six) and eleven (one). This classification concerns the residue word before testing the quadratic phase.

Write x and y for triples, δ for the zero indicator on either triple, u for the section label, and z for four further bits. The models have the form

    T = δ(x)+δ(y)+u[Q(x,y)+Σ zᵢdᵢ(x,y)+Σ z_(ℓ+2j−1)z_(ℓ+2j)],

with ℓ linear coupling forms dᵢ, k pairs indexed by j=1,…,k, and Q of degree at most two. The [representative list](check_triples672.py) gives k, the ℓ masks, and the monomial masks of Q, indexed from model 0. Coordinates x,y,u,z are bits 0–2, 3–5, 6, 7–10 in that order. Mask 0 in Q denotes the constant one. The [classification transcript](triples672_checks.txt) also lists the data by model number.

## Exhaustion

On u=0 the word is δ(x)+δ(y). The parallel section differs by a quadratic or lower correction. Use [the normal form at weight 640](triples640.md), splitting off pairs on z, clearing their mixed terms and translating x,y on u=1 to make the remaining couplings linear. The sign sum on u=1 must be 1024−2(672−224)=128. Thus the six-bit sign sum on the common kernel must be 8·2^k. The [sum tables](nine648.md) leave

    (k,ℓ) = (0,1), (0,2), (0,3), (1,1), (1,2).

The span of the dᵢ is classified under independent changes and exchange of the triples by the dimensions of its intersections with the two triples. Indeed take bases of both intersections and extend by the same number of independent complementary vectors on either triple, paired bijectively. In addition to the six lists of length one or two at weight 640 this gives the six length-three lists

    (1,2,4), (1,2,8), (1,2,12), (1,8,18), (1,10,20), (9,18,36).

On the common kernel of the dᵢ enumerate all restrictions of Q in degree at most two, with the constant fixed by the sign sum. Extensions giving the same restriction differ by products dᵢ times affine forms, removed by shifting the zᵢ. The checker groups the 14,824 completions under the [earlier orbit moves](check_triples640.py) on the restricted parallel word. These moves preserve the kernel and the first section, or translate within the kernel on u=1 alone. Any change of basis of the dᵢ is absorbed by the inverse change on the coupled coordinates.

This gives 25 representatives. The peak on nonzero frequencies must be 2·672−4·224=448. One representative fails. Among the remaining 24, the absolute Walsh histograms separate all except two. The [signature](check_high640.py) separates those too. It uses the joint histogram of Walsh transforms of the squared spectrum, absolute spectrum, zero indicator and indicator of the largest nonconstant magnitude. An affine change permutes the absolute spectrum by a linear map, so all four transforms change by the same permutation. Thus there are no further identifications.

Run `python3 check_triples672.py` with NumPy 2 and assertions enabled.
