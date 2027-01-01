# Weight 1280 and zero internal cubic — the odd matrix has rank at most two

By [the previous reductions](elliptic_constant.md), only direction dimension one remains and the J matrix vanishes on an index hyperplane. Write its values as α(x)B, α nonconstant affine. We exclude rank four and six for B. All costs are in the units of [the matrix argument](elliptic_variation.md).

Let rank B=2k. There is a J increase of at least 224 for k=2 or 112 for k=3 above the exact minimum weights and the 96 per zero matrix when K≠0. Indeed any nonzero linear coefficient on α=0 occurs at least twice there, costing at least 2·352 extra. A constant one there increases the cost by at least 800. Otherwise every J linear coefficient is α times an affine form. An external coefficient beyond the support of B occurs at least four times, costing at least 448 or 224 respectively. If absent, affine internal shears eliminate the coefficients. The constant still has odd weight, forcing a complementary weight in at least one high cell, as claimed.

The two F matrices sum to B. The following are all initial possibilities after requiring the J increase. The F half-ranks are ordered, n counts inactive indices on the first side, and b is the allowance **before** the increase. These entries follow by charging 16 at the origin, the inactive and odd costs of the matrix argument with 392 at rank six, and active costs 320,64,112,224 in order of half-rank for K=0 or 416,160,0,0 for K≠0. If K≠0 and the two F half-ranks are both at least two but not both two, at least four active cells owe 112 since equality of distinct divided squares is impossible at rank six.

| K | k | F | n | b |
|---|---|---|---|---|
| nonzero | 2 | 2,2 | 2 or 4 | 336 |
| zero | 3 | 1,2 | 4 | 176 |
| zero | 2 | 0,2 | 4 | 496 |
| zero | 2 | 1,2 | 2 or 4 | 496 or 624 |
| zero | 2 | 1,1 | 2 or 4 | 1136 |

For nonzero K both F matrices must have divided square K, hence all matrices are on its four-space. A projected J coefficient costs at least 448. An affine F projection adds at least 224 in addition to J's 224. Thus F uses four coordinates, impossible by the shifted budget.

For K=0 call the internal frequency labels the vectors of linear coefficients modulo the support of the fixed matrix on each side. A nonzero label at an inactive cell costs an extra 448,224,112 in half-rank 0,1,2. Among active cells of the same side, l identical labels in half-rank 0 or 1 increase the unshifted minimum by at least

    256·2^(half-rank)·(l−β(l)),

by the mean absolute sum bound on their identical frequency supports, as in [the index argument](elliptic_index.md). In particular a repeated pair costs 256 or 512. Four inactive indices in a hyperplane are an affine basis, since no plane lies in the inactive set.

Except in the last row, all J linear coefficients vanish on α=0. The F labels are therefore affine on each side. In the second row all four inactive low labels vanish, forcing a repeated active pair. In the third row all four inactive zero-matrix labels vanish and the four identical active labels cost 512 more. In the fourth row with n=4, at most one inactive low label is nonzero. The affine map then takes at most two values, again giving a repeated pair. For n=2, if the two low inactive labels vanish the corresponding six active indices use at most four labels. Otherwise their cost increases by 224 and all four high inactive labels vanish, forcing the four active high labels to agree. Their contribution to the absolute sum of the normalized spectrum of φ is at most 4β(4)=8. The six low cells contribute at most twelve, so the shifted budget is at most 5184. Yet the shifted cost is at least 5824−496−6·64−4·16+224+224=5328.

## Two low F matrices

These matrices use the four-space of B, since their sum has rank four. If a J linear coefficient on α=0 is nonzero the increase is at least 896. Projection of J outside the four-space then has dimension at most one. Indeed two dimensions require at least six nonzero projected positions and two of the zero-side cells already cost 896, so that even four further increases of 112 exceed the allowance. An independent affine projection of F costs at least 448. Therefore F uses at most five coordinates, contradicting a shifted minimum of 4048+896>4644.

Now the F labels are affine on each side. On the side with four inactive points at least three of those labels must be nonzero. In fact, with none the four identical active labels add 1024. With one, at most two active labels occur and the addition is at least 768, besides 224 for the inactive label. With two, the direction of the two vanishing labels also joins an active pair (each side has four active and four inactive points), giving an extra 512 besides 448. Every sum exceeds 1136−224. On the side with two inactive points at least one label must be nonzero, since otherwise the six active cells exhibit a repeated pair. This leaves just 16 after J's 224 and four charges of 224.

Thus all four and all six active labels on the respective sides must be distinct. The affine label maps have rank three on both sides. For the side with four active points, rank two would either repeat an active label or pair every active point with an inactive point of the same label. The latter would give a zero active label since one inactive label vanishes. A zero frequency in a low active cell costs more than 16 by the zero-frequency bound at the end of [the matrix argument](elliptic_variation.md).

Finally J vanishes throughout α=0, by the allowance. On either side translate that hyperplane to the side under consideration. The two quartic comparisons from [the index proof](elliptic_index.md) have half-rank four there, since the internal pair is augmented by three cross pairs. They both have weight at least 184. Taking the average over translations gives

    (1/2−b'/1024)(a+h/2)+b' ≥ 184,

where h is the inactive F weight, a its parity cost in points off the inactive support, and b' the parity weight on α=0 for J. The shifted budget is at most 5184 from the ten low active signs. Its minimum before parity is 4048+224+4·224=5168. Thus a+b'≤1 and h≤6·32+4·32+2, impossible. This excludes both high ranks.
