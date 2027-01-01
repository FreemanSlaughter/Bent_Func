# Dobbertin’s conjecture in twelve variables

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Previous stage](progress664.md) · [Reproduction script](verify_progress672.sh)

**The conjecture remains open.** The [construction](../lower_bound.py) gives balanced nonlinearity 2010. The question is whether a balanced function can reach at least 2012, equivalently have absolute Walsh peak at most 72. All weights below are for auxiliary words. A surviving residue need not give a Boolean function meeting the target.

## Degree nine at this stage

**Subsequent result.** The [next comparison](finish672.md) excludes the last twenty classes and raises the degree-nine lower endpoint to 680. The counts below record the input to that comparison.

The [classification](class672.md) gives exactly **99 affine classes at weight 672** before imposing the phase conditions. The phase comparisons exclude **79** of them. The twenty remaining classes all require at least ten essential variables. Equivalently, any surviving T of weight 672 has at most one independent period. At this stage the interval of necessary weights was still 672 through 952 in steps of eight.

| Minimum hyperplane weight | Classes | Excluded | Remaining |
|---:|---:|---:|---:|
|128|5|5|0|
|192|29|17|12|
|224|31|27|4|
|256|30|26|4|
|288|4|4|0|
|Total|99|79|20|

* **Zero nine-flat.** The [pencil calculation](pencil672.md) closes 24 classes. [Seventeen weighted eight-flats](cubic672.md) close both P10 records. This leaves P02, P03, P04, P05, P06, P07, P08, P15, P24, P25, P27, P28 at 192 and P29, P30, P31, P32 at 224.
* **Disjoint triples.** All [24 classes](triples672.md) fail, by [the seven larger covers](high_t672.md) and [the other seventeen](phasecore672.md).
* **Minimum 256.** The [smaller cores](phasecore672.md) and [ten-bit cores](boundary10_672.md) leave b21, b22, b23, b24. The [weighted derivative comparison](boundary17_672.md) closes the last two masks of b17. In b21 there are [17 masks with 219 budget pairs](b21_masks672.txt). Only the coupled branch remains in b23.
* **Minimum 288.** Four classes arise, one in two different section constructions. All four fail. The [final comparison](phasecore672.md) uses the intersections of the inactive flats in n0 and n1.

## Degree eleven

The [balanced comparison](end584.md) excludes classes II and III at weight 584. It uses the shared degree-four part on sixteen six-bit sections to reduce the problem to six templates. The balanced parity now requires weight **at least 588**. For both biases the weight remains at least 584. At that endpoint the lower bias t=992 requires u=448. At t=1056 both classes require u=448 or 512. In the latter case [class II](ii512.md) requires m=384 or 512 and [class III](iii512_switch.md) requires m=512. See the [complete remaining list and definitions](status584v.md).

The [sixteen degree-ten parity types](../degree10/allranks10.md) are unchanged.

## Reproduction and scope

These research notes extend the [preceding repository calculations](progress664.md). They use the [cubic spectral reduction](../spectral/cubic.md), [Kasami–Tokura classification](cubicfactor.md), [section tables](nine648.md) and [rank-ten framework](allranks.md). Each proof links the estimates it uses. The finite checks and the mathematical reductions both require review. No claim of publication priority is made.

Run from this directory with Python 3.11 or later, NumPy 2, Bash, and GNU C++17 on a 64-bit machine. Leave assertions enabled. Stored integer multipliers avoid a numerical optimizer at verification time. Phase orbits can take substantial time.

| Command | Checks |
|---|---|
| `bash verify_progress672.sh classification` | Pencil and triples enumeration, higher minima, signed equivalence on all 99 classes |
| `bash verify_progress672.sh phases` | All phase calculations claimed here, including partial covers |
| `bash verify_progress672.sh 584` | New balanced and biased comparisons from the earlier weight-584 reduction |
| `bash verify_progress672.sh` | All three groups |

The five minimum-128 models use the classification linked from [the pencil argument](pencil672.md). Their individual phase checks run in the phases group. For the earlier weight-584 classification run `bash verify_584v.sh`.
