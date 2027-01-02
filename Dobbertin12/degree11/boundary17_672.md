# Two final masks of b17

The [eight-flat tests](phasecore672.md) leave b17 masks 9051196899729568 and 9051201194696864 at nine pairs of allowances each. **Both are excluded** by combining the derivative test on a single flat with a weighted incidence count. Write D for the even defect parameter. The remaining pairs have

    320 ≤ D ≤ 336,     b ≤ floor(4(D−295)/3),     e ≤ 1920−4D.

Number cuts starting at zero in the [cut generator](corecuts672.cpp). Use two sets

    S = {2,3,11,12},     R = {4,5,8,9,15,16,17,18}.

On each cut let a be the inactive B weight and K its fourth part, so the eight odd fourth parts are K+Gᵢ where Gᵢ is the divided square of the phase polar. The ordinary floors give a≥16. The eight phase polars have ranks four twice and six six times. Each cut has a coupled direction h common to the radicals and projected derivative lower bound 128. The [checker](check_phasecore672.py) verifies those assertions with the polar matrices of the actual phase. We use the [stationary and moving comparisons](finish656.md).

## If the contraction of K by h is nonzero

All eight odd words have nonzero fourth part, hence weight at least 16. If a=16, then each rank-six label has weight at least 32 by the [small-partner test](last624e.md). A smaller weight would put the support of K inside the polar image, annihilating h. Thus e≥3(6·32+2·16)=672, impossible.

If a=24, then each rank-six label has weight at least 28. Indeed, at weight at most 24 the two-factor argument of that same test puts the support of K inside the polar image. Hence e≥3(6·28+2·16)=600.

## If the contraction vanishes

For any fixed K compute the [weight floor](finish656.md) wᵢ for each fourth part K+Gᵢ. Some nonempty set I of the eight words depends on h. Put vᵢ=32 for wᵢ≤24 and vᵢ=max(40,wᵢ) otherwise. The same stationary estimate requires

    e ≥ 3 ( Σ_{i outside I} wᵢ + max(128, Σ_{i in I} vᵢ) ).

If a=16, K is a four-volume on the annihilator of h. Enumerate all 11811 such volumes and all nonempty I. The minima are **672 on S and 624 on R** for both masks.

For a=24 we only need to disprove e≤592. No odd word can vanish as K has the type of weight 24, whereas Gᵢ is a volume at rank four or factorless at rank six. If no odd weight equals 16 then w may be replaced by at least 24 and v by at least 32, giving e≥672 by scanning the eight possible sizes of I. Otherwise K=V+Gⱼ with V a four-volume annihilating h. Try all eight labels and all such volumes, keeping only the exterior rank pair of a weight-24 fourth part. The minima are **624 on S and 648 on R**. The [enumerator](corevolume672.cpp) uses the rank tables and reduced row echelon bases of the earlier proof.

## Counting points

All twelve flats together have maximum multiplicity six. Doubling the weights on S gives maximum multiplicity eight. A quartic on eight bits has no weight strictly between 16 and 24, or strictly between 24 and 28.

* For D≤324 the cap on b is at most 38. On S we need a≥24 since e≤640. The weighted sum is at least 2·4·24+8·16=320, exceeding 8·38.
* For 326≤D≤330 the cap on b is at most 46 and e≤616. Every cut now needs a≥24, so 12·24>6·46.
* For 332≤D≤336 the cap on b is at most 54 and e≤592. Every cut needs a≥28, so 12·28>6·54.

Reproduce the phase cover and all comparisons with `bash verify_core672.sh b17`.
