# Guide to the proposed polar rank bound

**Statement.** Suppose a balanced Boolean function on twelve bits has degree eleven and nonlinearity at least 2012. Then the polar rank of T is at least six. Here T is W/8 modulo two on the kernel of the parity of W/4, with W the unnormalized Walsh transform.

This is a computer-assisted proof draft. The code checks the finite steps and the notes give the mathematical reductions. An independent review of both would be valuable. The [three-page report](../RankReduction.pdf) summarizes what the result would establish. The definition of T matters here. Its rank is not the degree of the original function.

## Rank two

[Normalization](linear11.md) excludes rank zero. [The first rank-two comparison](ranktwo11.md) leaves only weight 1536. See [the all-rank notes](allranks.md) for the earlier weight and degree reductions. Use [the four-cell proof](quadraticcells.md) to obtain a common nonzero cubic, [the no-factor theorem](nofactor.md) and [the two](split6.md) [weight-448 proofs](overlap448.md) to get w≥512, and [the energy bound](upper11.md).

The [nine-variable orbit calculation](cubic9.md) with the [rank-six](factor6.md) and [rank-eight](factor8.md) factor arguments leaves nineteen IDs. The IDs in the following table partition that exact list. The local profile numbers used inside the proofs are separate from these orbit IDs.

| Cubic IDs | Count | Exclusion |
|---|---:|---|
| 8, 10, 19, 62 | 4 | [Full support, affine action on corrections](fullsupport.md) |
| 6, 7, 13, 15, 16, 44 | 6 | [Support eight, the last 88 triples](fullsupport.md) |
| 9, 11, 12, 47 | 4 | [Normal forms on unused coordinates](lowdim.md) |
| 3, 4, 5 | 3 | [Vanishing flats and moments](small.md) |
| 1, 2 | 2 | [Shared quartics, spectral overlap and the last ten profiles](lasttwo.md) |

## Rank four

Earlier arguments remove weights [768](weight768.md) and [1024](six.md). The balanced case uses [the single triple](h1.md), [the five-coordinate case](h2.md), [the matrix argument](notes2.md), [constant matrices](const.md) and [one direction](vary.md). For [weight 1280](elliptic4.md) there are four internal cubic types. The following list uses d for the dimension of the common linear image of the two quadratic class maps, modulo contractions of the given cubic. When the cubic is zero the maps give the actual polar matrices.

* **H=0.** Exclude [dependence of J on the indices alone](elliptic_index.md), then exclude [d≥3](elliptic_variation.md), [d=2](elliptic_two.md), [d=0 and d=1 without a zero odd matrix](elliptic_constant.md). With d=1 and a zero odd matrix the nonzero value has [rank four or six](elliptic_high.md) or [rank two](elliptic_last.md).
* **H=abc+def.** Use the [equal-image reduction](elliptic_pair.md) and [distinct-image comparison](distinct.md).
* **H=a(bc+de).** The [factor proof](ellfact.md) handles both varying and constant classes, including the final frequency comparison on the two layers.
* **H=abc.** Write u for the four remaining internal bits. Use the [initial bounds and constant cases](triple.md) and [constant-image completion](triple_extra.md). For d≥1 exclude [a nonzero pure u term anywhere](tripmix.md). When both pure parts vanish, the two remaining matrices record just the mixed products. Exclude [d≥2](mixed.md). For [d=1](triple_one.md) only the odd ranks 0 and 1 with an uncorrected triple on the zero half need further analysis. The [higher ranks](triple_high_mixed.md) and [lower ranks](triple_low.md) of the two even matrices exhaust the choices. The shared-frequency bounds in mixed.md are local and can also be used for d=1.

The full verification commands and saved outputs are listed in the [project overview](../README.md). Statements in earlier snapshots about surviving classes describe intermediate steps.
