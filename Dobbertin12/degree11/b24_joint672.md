# Two vanishing nine-flats in the final b24 comparison

Start with the [51 records of b24](b24_672.md). Indices of records, cuts and labels start at zero. The [checker](check_b24_joint672.py) verifies 79 allowances on 38 records directly. A second argument below handles all 14 allowances on records 45 through 48. Twelve of the 79 direct comparisons are also covered by the [rank-seven pair](edge_b24_672.md). The [coverage ledger](coverage_b24_672.tsv) counts each allowance once.

## A joint test through 623

On a cut, write Fᵢ=K+Gᵢ for the fourth part of the odd correction on label i. The Gᵢ are the divided squares of the eight phase polars. Use the [joint enumeration](joint656hi.cpp) described in the [b23 proof](mixed_b672.md), with the individual costs 3dᵢ+4zᵢ at weight dᵢ from [the eight-bit comparison](nine624e.md). The routine returns lower bounds for the inactive weight, all eight odd weights and the total cost. It discards choices above a given cap E on e.

The alternatives of a zero, at least two weights of 16, or exactly one weight of 16 work unchanged up to E=623. In the last alternative at least 7−⌊(E−552)/12⌋ of the other labels have weight 24. When all weights are at least 24, at least

    8 − ⌊(E−576)/12⌋

of them are 24 since the next possible weight is 28. This number is five for 612≤E≤623. The extension uses that threshold in the factor-plane enumeration and includes the first four labels as possible pivots. The earlier thresholds are unchanged. The checker lists a cut and cap for each of the 38 direct comparisons. The returned lists are empty, excluding every smaller cap on the same record as well.

## Records 45, 46, 47 and 48

Use coordinates numbered from one. The cap E is 576 on the odd-numbered records and 616 on the even-numbered ones. On cuts 0 and 7 the joint test at 616 gives only the following vector of odd weight floors, of total cost 576.

    32, 0, 32, 0, 32, 32, 32, 32

A zero floor requires a zero fourth part. A nonzero word of degree at most three on eight bits would have weight at least 32, exceeding the remaining cost allowance of 40 after multiplication by three. Both zero floors therefore give actual zeros. The corresponding parallel sections in the two cuts show that C vanishes on each of the nine-flats

    x₁=1, x₉=0      and      x₂=1, x₁₀=0.

Now take cut 15 with labels x₃,x₉,x₁₀ in increasing bit order. On label zero, the support of C lies in x₁=x₂=0. Factoring the two affine indicators leaves degree at most two. Thus F₀=x₁x₂Q in the exterior algebra, for a two-form Q on the remaining six coordinates. There are only 2¹⁵ possibilities. Each gives K=F₀+G₀ and fixes the other seven fourth parts.

After charging the [weight floors](finish656.md), every surviving K ignores the final direction h, represented by mask 128 in these section coordinates. All phase polars also annihilate h. Hence the eight derivatives of C along h are quadratic or lower on the seven-bit quotients. Their total weight is at least 128 by the [projected derivative bound](high640.md), as checked on these masks.

Write wᵢ for the weight floor of Fᵢ. On a label depending on h use vᵢ=32 for wᵢ≤24 and vᵢ=max(40,wᵢ) otherwise. This is the [strengthened stationary estimate](finish656.md). A dependent word weighing less than 40 has its support above an affine five-flat supporting the derivative, forcing a zero, volume or weight-24 type fourth part. Minimize over all nonempty sets I of dependent labels.

    c ≥ Σ_{i outside I} wᵢ + max(128, Σ_{i in I} vᵢ)

| Record | E | Fourth parts retained | Lower bound on c | Maximum ⌊E/3⌋ |
|---:|---:|---:|---:|---:|
|45|576|4|200|192|
|46|616|9|216|205|
|47|576|2|208|192|
|48|616|9|216|205|

Every row contradicts 3c≤e≤E. Run `bash verify_b24_joint672.sh` to regenerate the model, run the joint comparisons and check the [central enumeration](b24_central672.cpp). The full joint pass can take several minutes.
