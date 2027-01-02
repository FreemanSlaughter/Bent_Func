# Weight 584 in degree eleven

Use the [three varying-radical classes](vary584v.md). The [fixed-radical case](fixedrad_end.md) is already excluded. The [balanced comparison](end584.md) now excludes both previously surviving classes at t=1024. Thus **the balanced correction weight is at least 588**. The biased lower bound remains 584.

For biased T=q on ten bits put n=t/2, M=Δ_z F, m=wt M and u=wt(q+M). For classes II and III the polar of q+M has rank six, so u is 448, 512 or 576. The polar of M has rank four, giving m in {384,512,640}. The case m=512 is exactly when M has a nonzero slope on the six-dimensional radical of that polar. Entries list what the current arguments leave open.

| Class | t=992 | t=1024 | t=1056 |
|---|---|---|---|
| I | excluded | excluded | excluded |
| II | u=448 | excluded | u=448, or u=512 with m=384 or 512 |
| III | u=448 | excluded | u=448, or u=512 with m=512 |

Class I follows from the [biased](biased584v.md) and [balanced](balanced584v.md) comparisons. For II and III the earlier balanced reduction was followed by a [quartic and moment comparison](end584.md). In the biased case both [II at u=576](ii576.md) and [III at u=576](iii576.md) are excluded. At u=512 [class II excludes n=496 and m=640](ii512.md). Class III at u=512 is excluded when [M depends only on the four labels](iii512_labels.md) and when [M has a slope and n=496](iii512_switch.md).

See the [verification guide](progress672.md) for the new calculations. The preceding stage is reproduced by `bash verify_584v.sh` and recorded in [the earlier transcript](quartic584v_checks.txt).

An independent exclusion of class II at t=1024, by two linear steps with integer certificates, is in [close584v.md](close584v.md) and was confirmed by a referee. For class III at t=1024 it proves only the necessary condition H′+q₀=x₁+x₂+x₃+x₄+x₅+[x₁=x₂=x₃=x₄=x₅] on L=1.

Note for reuse at other weights. In `check_vary584v.py`, function `higher_ranks()`, the line `assert s.sum() == 0` for a non-bent quadratic sign holds at weight 584 but fails at 576 and 580, as the referee of this suite found. A copy of that function for another weight must replace the assertion by a plain discard.
