# Status of weight 584 with varying radical

This page only collects the current state of the three classes of [the classification](vary584v.md). It supersedes the status table at the end of that note, which was written before the later cases were done.

| class | t=992 | t=1024 | t=1056 |
|---|---|---|---|
| I: core 232, L=x₁(1+x₂+x₃+x₄+x₅) | excluded, [biased584v.md](biased584v.md) | excluded, [balanced584v.md](balanced584v.md) | excluded, [biased584v.md](biased584v.md) |
| II: core 232, rank pair (2,3) | open | excluded, [close584v.md](close584v.md) | open |
| III: core 260, rank pair (2,3) | open | open | open |

The exclusion of class II at t=1024 uses the reduction in [balanced584v.md](balanced584v.md), where P is the indicator of one label and H is an odd set of labels inside L=1, and the two steps of [close584v.md](close584v.md), with integer certificates.

For class III at t=1024 the same notes prove necessary conditions only: P is one label, H is an odd set of labels inside L=1, and the digit H′ on L=1 is the single word H′+q₀=x₁+x₂+x₃+x₄+x₅+[x₁=x₂=x₃=x₄=x₅]. This word is not excluded.

The biased cases t=992 and t=1056 of classes II and III have not been started.

All programs are run by `verify_584v.sh`. Its recorded output is `quartic584v_checks.txt`.

Note for reuse at other weights. In `check_vary584v.py`, function `higher_ranks()`, the line `assert s.sum() == 0` for a non-bent quadratic sign holds at weight 584 but fails at 576 and 580, as the referee of this suite found. A copy of that function for another weight must replace the assertion by a plain discard.
