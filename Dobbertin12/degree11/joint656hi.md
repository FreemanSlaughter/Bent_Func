# A joint comparison of the eight sections at weight 656

> **Historical calculation.** The endpoint list did not cover earlier, larger e allowances in groups of equal incidence floors. Its counts below describe the endpoint experiment only. The [complete comparison](finish656.md) opens all groups and excludes all 728 masks.

Continue with the [phase calculations at 656](high656hi.md). They leave 728 phase records of the four disjoint-triples classes. We compare all eight parallel sections of a cut through their common fourth part.

**Status.** Unfinished revision in progress. The helper and checker on disk already extend the candidate list to costs up to 611 and add a period test. The statements and counts in this note, and the recorded transcript, are those of the first version with costs up to 551. The list of remaining records may already be the shorter one of the extension.

**Result.** The classes t0 and t1 are excluded. For t3 six records remain and for t2 there are 128. They are [listed](joint656hi_survivors.txt) and are not excluded here.

| Model | Records | Excluded | Left | Steps left |
|---|---:|---:|---:|---:|
|t0|16|16|0|0|
|t1|6|6|0|0|
|t2|564|436|128|134|
|t3|142|136|6|6|

## The candidates for the common fourth part

Fix a cut. The even word on the inactive section has fourth part K, and the odd word on section i has fourth part K+Gᵢ with Gᵢ=Γ(Pᵢ), weight dᵢ, and cost 3dᵢ+4zᵢ. The weights are 0, 16, 24, 28, 30, or at least 32. A word of weight 16 is the indicator of a four-flat, and its fourth part is the volume of four independent linear forms. A zero word has fourth part zero. These facts and the [charges for zᵢ](nine624e.md) are those of the [pair comparison](high640.md).

**Lemma.** If the cost of the cut is at most 551, then K equals some Gᵢ, or there are two sections i<j for which K+Gᵢ and K+Gⱼ are each zero or a volume.

*Proof.* A section of weight at least 24 costs at least 72. So some section has weight at most 16. If two do, the second alternative holds. If exactly one does and its weight is 16, the cost is at least 48+7·72=552. Hence it vanishes and K=Gᵢ. ∎

There are 200787 volumes. For i<j put D=Gᵢ+Gⱼ. If D=0 every K=Gᵢ+V with V a volume is a candidate. Otherwise the candidates are K=Gᵢ+V with V and D+V volumes, and then the second multiplication rank of D is at most 12 by subadditivity. Together with the eight forms Gᵢ this is a complete list under the hypothesis of the lemma.

## The floor

For a candidate K and a section i let R₁,R₂ be the exterior multiplication ranks of F=K+Gᵢ on linear and quadratic forms. If F=0 the word is cubic or lower, and its least cost is that of the zero word. Otherwise its weight is at least 2+2R₁+R₂ by the [support pairing bound](nine624e.md). Round this up to a weight in the list whose second rank can be R₂, with ceilings 6, 10, 14, 12 at weights 16, 24, 28, 30, exactly as in the pair comparison. The least cost at weights from that value on, summed over the eight sections, is a lower bound t(K) for the cost of the cut. Therefore

    e ≥ min(552, min t(K)),

the minimum over all candidates. Call this the joint floor of the cut. A budget step whose cap on e is below the joint floor of some cut is excluded.

The [helper](joint656hi.cpp) uses the rank and cost routines of the pair helper. The [checker](check_joint656hi.py) reads the 728 records, takes the cuts in the order of decreasing number of sections of rank six, and stops at the first cut whose joint floor exceeds every cap up to 551 of the record. Steps with caps from 552 on are kept.

Of the 1231 steps, 1091 are excluded. Each of the 22 records of t0 and t1 has a single step, with cap 483 or 532, and a cut with joint floor above it. So t0 and t1 are excluded.

## What remains

The 140 remaining steps are listed as b:e with the caps on b and e, as in the earlier list.

| Model | Step | Records |
|---|---|---:|
|t2|64:568|4|
|t2|64:576|8|
|t2|72:579|51|
|t2|77:581|53|
|t2|48:592|12|
|t2|64:600|4|
|t2|50:603|2|
|t3|77:581|4|
|t3|5:674|1|
|t3|0:688|1|

Six records of t2 have two of these steps. All caps are above 551, where the lemma does not apply. From 552 on a single section of weight 16 is possible, and from 576 on all eight sections can have weight 24. A complete candidate list there needs the fourth parts of weight 24 as well. This is not done here.

## Controls

* The 200787 volumes of the helper agree with an independent enumeration, which expands the product of four linear forms for every echelon basis.
* The divided squares and both multiplication ranks of the helper agree with the definitions on 300 random pairs of polars. The five fourth parts of weight below 32 get the ranks and weights of the [table](nine624e.md).
* For eight equal polars of rank six the answer is known. The candidates are G and G+V, with all sections zero at cost 128 or all of weight 16 at cost 384. The checker confirms this for the list and for 300 random volumes. It also checks eight equal polars of rank four.
* On six cuts of actual records with eight distinct divided squares the complete list of candidates and floors agrees with a direct enumeration in Python. Three of them have candidates within the cap and three have none.
* The comparison leaves 140 steps, so it can fail.

## Current verification

Run [verify_finish656.sh](verify_finish656.sh) for the replacement calculation. The previous joint program was left mid-revision without its certificate. Only its period routine and its C++ primitives are used in the current proof.
