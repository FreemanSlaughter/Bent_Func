# Status of weight 584 with varying radical

This page only collects the current state of the three classes of [the classification](vary584v.md). It supersedes the status table at the end of that note, which was written before the biased case of class I was done.

| class | t=992 | t=1024 | t=1056 |
|---|---|---|---|
| I: core 232, L=x₁(1+x₂+x₃+x₄+x₅) | excluded, [biased584v.md](biased584v.md) | excluded, [balanced584v.md](balanced584v.md) | excluded, [biased584v.md](biased584v.md) |
| II: core 232, rank pair (2,3) | open | open | open |
| III: core 260, rank pair (2,3) | open | open | open |

For classes II and III at t=1024 the following necessary conditions are proved with integer certificates.

* [balanced584v.md](balanced584v.md): P is the indicator of one label and H is an odd set of labels inside L=1.
* [close584v.md](close584v.md): the digit H′ on L=1 is one of eight explicit words in class II and one explicit word in class III. In particular the affine part of q is not constant along the radical of pol L.

The remaining words are not excluded, and nothing is claimed beyond these conditions. The biased cases of classes II and III have not been started.

All programs are run by `verify_584v.sh`. Its recorded output is `quartic584v_checks.txt`.
