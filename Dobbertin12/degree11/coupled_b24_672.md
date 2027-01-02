# Coupled cuts for b24 at weight 672

**Result.** The following tests exclude 32 allowance pairs from the [51-record list](b24_masks672.txt). All mask and cut indices start at zero. Use the [b24 notation and radical lemmas](b24_672.md). Each chosen cut has a free bit h in all eight polar radicals Rᵢ. Its coordinate mask in the section is 128, and the [projected derivative bound](high640.md) is μ=128. Write a for the inactive weight, dᵢ for the odd weights, c for their sum, K and Fᵢ=K+Γ(Pᵢ) for the respective fourth parts. Thus 3c≤e and a+8≤b.

Put H=ιₕK, the common contraction of all nine tops. In the stationary case H=0 the [derivative argument](finish656.md) applies. The labels depending on h have weight at least 32 each and at least 128 in total. A dependent word weighing less than 40 has top zero or a top with at least two independent linear factors.

When Pᵢ has rank six and both K and Fᵢ have at least two factors, both tops are supported on the image Wᵢ of Pᵢ. In fact the two factor spaces are disjoint and contained in Wᵢ by the [small-partner argument](last624e.md). The common contraction on any element of Rᵢ must be divisible by four independent factors and hence vanishes. The divided square of a rank-six polar has no linear factor.

## All twenty pairs 33:672

Here a≤25 and c≤224. On each mask take the first coupled cut with all ranks six. On 11 masks cut 1 has radical span dimension six, on two masks cut 1 has dimension seven, and on seven masks cut 15 has dimension five. Each individual radical occurs at most twice. The only possible inactive weights are 0,16,24 by the low-weight classification. A zero would require each dᵢ≥32 by [rigidity](last448.md).

At **a=16**, every dᵢ is at least 24 and any dᵢ below 32 is 24 by the small-partner argument. Some such label exists, so H=0 by the two-factor comparison. For i dependent labels,

    224 ≥ c ≥ 24(8−i)+max(128,32i).

This forces i=4, with all four dependent labels of weight 32 and the other four of weight 24. Thus every odd fourth part has two factors, since a zero top would make K a factorless divided square. Every Rᵢ annihilates K. The annihilator of this volume has dimension four, contradicting the radical span.

At **a=24**, first suppose some dᵢ≤24. A zero word is impossible, so the two-factor comparison gives supp K=Wᵢ and H=0. Only the at most two labels with this image can weigh below 28 or be dependent at weight below 40. Allow two such labels, with k of these and i of the other six dependent. Then

    c ≥ 16(2−k)+28(6−i)+max(32k+40i,128) ≥ 244.

The last minimum is over 0≤k≤2, 0≤i≤6. Otherwise every dᵢ must equal 28. Now H≠0 because the stationary case requires a dependent label of weight at least 32. Each Rᵢ contains a line annihilating K by the [24 and 28 comparison](b24_672.md). Since h does not annihilate K, each Rᵢ lies in the sum of the line through h and the two-dimensional annihilator of K. This contradicts the radical span again.

## Twelve more pairs on cut 1

Take the following five records and their pairs with e>611. All section ranks are four or six. The first two comparisons use only the largest cap on the record.

| Record | Pairs | Largest cap | Stationary test | Moving with a 16 |
|---:|---:|---:|---:|---:|
|6|4|640|696|696|
|21|3|640|684|702|
|22|3|640|696|696|
|26|1|624|648|684|
|27|1|624|648|684|

The stationary column uses the [existing cut test](finish656.md), which tries zero odd words and then requires at least two weight-16 words at these caps. Its reported number need only exceed the cap. In the moving case H≠0 no odd word vanishes. Suppose dᵢ=16. Its top is a volume on a four-space of covectors meeting the annihilator of h in a three-space. Shear the free bit by a linear form in the other seven coordinates to put the free coordinate covector in this four-space. Such a shear preserves h and every divided square since each square uses only the other covectors. There are just 11,811 normalized volumes V, one per three-space on seven bits. For every i and V use K=V+Γ(Pᵢ) and sum three times the [weight floors](finish656.md) of K+Γ(Pⱼ). The [enumerator](coupled_b24_672.cpp) gives the last column.

It remains to consider H≠0 with every dᵢ≥24. The set L of labels weighing 24 is a clique for exterior multiplication rank R₁(Γ(Pᵢ)+Γ(Pⱼ))≤7 by the [common-contraction argument](finish656.md). Also 3(224−4|L|)≤e. For each pair check every subset with both properties.

* If b−8≥32 there is no such subset.
* If b−8<28 every such subset includes a rank-six label. At that label the two-factor comparison gives H=0, since the positive inactive weight could only be 16 or 24.
* In the remaining range every such subset contains two rank-six labels with distinct radicals. In addition to the previous restrictions, a=30 is impossible opposite 24 and at a=28 both radicals contain the unique line annihilating K. This line differs from the line through h since H≠0. The two radicals would coincide.

Run `bash verify_coupled_b24_672.sh` with GNU C++17 and NumPy 2. The [checker](check_coupled_b24_672.py) regenerates the model and its cuts and reads the pair list from the earlier [b24 verification](verify_b24_672.sh).
