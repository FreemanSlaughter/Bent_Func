# The eleven classes at the new boundary

Let T be the eleven-bit cubic of the [degree-nine reduction](progress640.md) of weight 640. Assume both levels meet every hyperplane. Write m for the smallest hyperplane weight. If m≥256, then m=256 and there are exactly eleven affine classes. The [checker](check_high640.py) prints the monomial masks of representatives 0 through 10 in the [transcript](high640_checks.txt). Bit zero selects the first variable. A mask of zero gives the constant one.

## The second cut

Apply the [two variance tests](nine632.md) with w=640. The first allows m=256,264,272,280,288. On a light ten-bit section U let r be the smallest hyperplane weight. Then

    (6m−1280)/4 ≤ r < 128.

The left inequality follows by restricting the nonconstant peak, and the second variance test gives the right one. In particular r≥64. By [Kasami–Tokura](cubicfactor.md) a light nine-bit section either has a linear factor or is the sum of two disjoint triple indicators. In the first case m≥3r by the zero eight-flat, as in the previous proof. Either r=64, forcing m=256, or r≥96, forcing m=288 and then r≥112, impossible.

In the second case r=112. The peak 96 of the light section forces m≥272. The [previous argument](nine632.md) excludes 272 and 280 without any change, since after choosing U it uses only m. At 288 the parallel nine-bit sign sum is 160. One quadratic pair among the extra three bits gives at most 144 and a coupling repeats magnitude 160 away from zero, exceeding the peak 128. For the pair bound, the six-bit cubic and its complement have weights at least 14 since their common top is the sum of disjoint triples and has no linear factor. The other three bits are therefore absent.

As in the [disjoint triple classification](triples640.md), on the second label translate the triples to remove internal pairs and diagonalize the cross matrix. Test the four ranks and two three-bit linear masks. The scalar sign sum before restoring the three dummy bits must have magnitude 20. The two six-bit magnitudes at each nonzero mask must sum to at most 16 since both sums and differences are bounded. The sole possibility is

    U=δ(x)+δ(y)+u(1+x·y),

where δ indicates the zero triple. On seven bits its sign sum is 56. The nonconstant magnitudes 0,8,16 have multiplicities 28,63,36.

The other ten-bit section has weight 352 and sign sum 320. It too ignores the three extra bits. A pair or nonzero coupling would repeat that magnitude away from zero by translating in an extra direction with nonzero polar row, contrary to the peak 128. A lone uncoupled linear term would make the sum zero. On seven bits the remaining Parseval energy is 128²−40²=14784, exceeding the allowance 28·16²+63·8²=11200 from the two parallel sections. This excludes m=288.

## Enumerating m=256, r=64

Use two label bits. The first nine-bit word is δ(x) on a triple x, with six additional coordinates y. The other three weigh at least 192 by joining each to the first. Their sum of weights is 576, so each weighs 192. Each equals δ plus a quadratic or lower correction, and the three correction polars sum to zero by the degree bound. Translate x by linear functions of the two labels to clear the internal x pairs in the first two corrections. This clears them in all three.

For a single correction split off k nonsingular pairs on y. After removing their couplings, let ℓ independent x forms couple to the remaining y coordinates. The required sign sum 128 gives k+ℓ≤2. If ℓ=0 the three-bit sign sum has magnitude 2·2ᵏ but is two modulo four by odd weight, so k=0. Then the three-bit word or its complement has weight three. Three points lie in an affine plane, giving magnitude six at a nonzero mask, hence 384 in nine bits, impossible. The possible (k,ℓ) are (0,1),(0,2),(1,1).

The three pure y polars are, up to basis and label changes,

    0,0,0          ab,ab,0          ab,ac,a(b+c).

Indeed two distinct simple forms with simple sum have intersecting factor planes. On the common radical the first two mixed matrices together map into a pair of three-spaces. Choose a basis of their joint image and omit the kernel, since a nonzero sign sum rules out uncoupled linear terms. The dimensions needed are at most 4,2,2 in the three cases respectively by the bounds on ℓ for the first two labels. The checker enumerates all such subspaces, allowing simultaneous basis changes of the triples. An accompanying affine translation preserving the first indicator is available if needed.

In the second case shift a,b by linear forms in x to clear the first two mixed columns of the first correction. In the third case also shift c to clear the a column of the second correction. The remaining columns on a,b,c are (0,0,i) and (0,j,k). The third correction has column i+j+k in the b+c direction of its radical. The shifts may reintroduce internal x pairs, cleared again by the label translations. All lower coefficients are enumerated by translating each sign spectrum to the prescribed sum with the correct sign. The checker tests the four signed sums at every other mask. The label-only peaks satisfy the bound automatically.

## Checking equivalence

Normalize y translations separately on the last three labels. These extend to an affine map of the label plane since three distinct points form an affine basis, and the first word ignores y. The remaining comparison uses the Walsh transform of the sign. Its nonzero support spans the displayed core, so different core dimensions cannot be equivalent. Group by magnitude counts and the joint histogram of autocorrelations and transforms of magnitude functions. These are affine invariants.

The search maps a frequency basis chosen in the nonzero support to a second basis. Signs on the basis determine a translation. At each extension check equality on the new coset, with that character. The optional colors are obtained by transforming indicators of color classes, starting from magnitudes and alternating between the two spaces, so equal colors are necessary. At completion verify invertibility, linearity and the full signed equality. This exhausts affine equivalence by Fourier inversion. The same search provides actual automorphisms for the [phase calculation](high640.md).
