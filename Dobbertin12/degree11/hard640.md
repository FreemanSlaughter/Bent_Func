# Final section tests for U5b–U13 at 640

The remaining 376 phase records all fail. This finishes the [phase cover](medium640.md) of the minimum-192 classes with sections 0,192,192,256. For each record use the phase q in the given core coordinates, followed by any free pair coordinates, coupling coordinates and unused coordinates. All records have Walsh magnitudes 0 and 64. Use b≤4(d₀−281)/3 and e≤1920−4d₀, scanning even d₀ from 282 to 444. At 446 the e bound is below 144. With an unused bit scan b from 0 to 205 and require 9e≤6168−30b by the unused-direction moment. In both cases require e≥144 and e≥3 times the [nine-bit pair floor](nine576i.md) from the original four labels.

## Incidence of eight-flats

For a model with d core bits take every three-dimensional normal space in those d bits and each translate of its kernel on which T vanishes. Include all free coordinates to obtain inactive eight-flats. Compute the eight phase polars on each parallel family. They are quadratic restrictions because the cubic terms on the common direction vanish, as witnessed by the inactive translate.

Apply [the charge table](nine624e.md) at the upper bound for e. On cuts with all eight ranks six apply the [radical multiplicity and coupled-direction arguments](smalltriples640.md). More explicitly, for radical multiplicity m raise the B floor to 32 when e<576 and e<3(224−12m). If a combination ν of the free coupling masks belongs to the normal space and the exterior product νT₃ is nonzero, raise the floor to 16 or, when e<624, to 24. Here T₃ is the cubic part. The checker verifies the product directly for each mask used, so this step works even when other masks could be factors.

Let A denote the incidence matrix on the core and y the vector of floors. Using the [integer weights](hard640.json) w require max y≤b and

    w·y ≤ b max(wA).

The weights are merely certificates. Their nonnegativity and all inequalities are verified in integer arithmetic.

## Small c and extra incidence

If a free direction couples to a nonzero slope on the original labels and some pair of their C fourth parts has difference of linear multiplication rank at least seven, use c≥144 on the records flagged by the checker. These records exclude U12b. By [nonstationarity](medium640.md) all four C words have nonzero common fourth-part contraction in this direction. If c<144 each weighs 32 by the gap to 48. Their volume tops would share three factors, so every pair difference would be a volume or zero and have linear multiplication rank at most five. This proves the bound.

Also require c≥160 if any eight-flat cut excludes c≤158 by [the eight-section fourth-part tests](nine608hi.md). Finally use the greedy integer incidence test of [the other 640 calculation](smalltriples640.md) to find and verify a nonnegative multiplier p with p·y>b max(pA) for every remaining budget. Equal vectors y need only be tested at their largest remaining b.

| Model | Cuts | Weighted | Small c and pair tests | Extra incidence |
|:---|---:|---:|---:|---:|
|U6|283|8|9|1|
|U8|263|12|3|3|
|U9|381|20|0|0|
|U10|377|24|0|0|
|U11|321|130|6|5|
|U11b|267|5|0|0|
|U12|437|0|0|1|
|U12b|558|11|0|0|
|U13|325|82|3|4|
|U5b|391|49|0|0|

Run the [checker](check_hard640.py) after the [phase cover](medium640.md) with the same output directory.

    python3 check_hard640.py /tmp/medium640
