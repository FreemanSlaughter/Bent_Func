# Balanced parity for all orthogonal rank-two models on the minimum core

This extends the [balanced comparison at 584](balanced584v.md) to a family that will recur at later weights. It is a statement about models, not a classification at those weights.

**Claim.** Let B=1+σ₃+σ₄ on ten bits, Q=pol σ₂, and let L indicate an affine eight-flat {ℓ₁=ℓ₂=1} whose normals satisfy n₁Q⁻¹n₂=0. Put J=B+zL and w=wt J. Then w is one of

    560, 576, 584, 592, 600, 608, 616, 624, 632, 656,

and for w≥592 the model J does not occur at t=1024 in the [rank-ten normalization](allranks.md).

At the three smaller weights some triples survive the energy comparison. Those weights are treated in the [proof at 560](j2balanced.md), the [proof at 576](balanced576.md) and [class I at 584](balanced584v.md), and are not re-examined here. When the normals are not orthogonal, Q+pol L has rank eight and w is 4 modulo 8. Those models are not treated here.

## Enumeration

Coordinate permutations preserve B and Q. Up to them a pair of distinct nonzero normals is given by the two weights a≤b and the overlap o, and the flat by two more constants. Orthogonality is ab−o even, since Q⁻¹=Q=J−I. The [checker](check_family584v.py) lists all 280 such cases. It verifies in each that Q′=Q+pol L is nonsingular and that Q and Q′ have rank six on the common direction space of the four label sections. The numbers of cases by weight are 14, 27, 27, 5, 86, 43, 10, 27, 27, 14 in the order above.

## Comparison

The hypotheses listed for class I at 584 hold in every case, so the same digits, rows and deductions apply with e=(ℓ₁,ℓ₂). For each case of weight at least 592 the checker verifies [integer multipliers](family584v.json) for the following chain.

1. wt P<128, so P=0.
2. Then wt N<64, so N=0, and wt E is even and at least twelve by [sparse reconstruction](bal560.md).
3. Either the rows with P=N=0 give wt E<12, a contradiction, or the chain continues.
4. H has fewer than 128 ones outside S, so H=εL. Then N′ has fewer than 64 ones outside S and vanishes there.
5. For every triple of counts of H₀ at G=1,−3,5 over the 2048 affine corrections of q₀, dropping the lower bound of the first energy identity gives Σ(u²+c²)<1024².

Cases with the same label counts and the same triples have the same rows. There are 35 such row sets.

| w | Cases | Ending |
|---:|---:|---|
| 592 | 5 | 5 triples, energy at most 1046951 |
| 600 | 86 | 11, 13 or 15 triples, energy at most 1046773 |
| 608 | 43 | 13 or 19 triples, energy at most 1041012 |
| 616 | 10 | 17 triples, energy at most 1037015 |
| 624 | 27 | wt E≤11 |
| 632 | 27 | wt E≤8 |
| 656 | 14 | the certified bound on wt E is negative, so the rows with P=N=0 are inconsistent |

No triple survives, so neither reconstruction beyond the floor twelve nor the moment enumeration is needed from 592 on.

## Verification

    python3 check_family584v.py

It uses integer arithmetic only and takes about seven seconds. Each certified comparison is also evaluated without multipliers and with single multipliers removed, as controls.
