# A single cubic class at weight 664 and its exclusion

In the [degree-nine reduction](../spectral/cubic.md) let T be the eleven-bit residue with both levels meeting every affine hyperplane. Write δ for the indicator of the zero triple.

**Theorem.** Up to affine equivalence the only such cubic of weight 664 is

    T(x,y,z,u) = δ(x) + δ(y) + u(z₁z₂+z₃z₄).

It fails the phase conditions for a balanced twelve-bit function of nonlinearity at least 2012. In particular the [exclusion at 656](finish656.md) extends to 664.

## Classification

Use the [variance comparisons and section sum tables](nine648.md). Write m,r,r₂ for the successive minimum section weights on ten, nine and eight bits, respectively. At a split into parallel sections the two Walsh values above a frequency are the sum and difference of the section values. Hence the sum of the absolute section values is bounded by the parent peak at any nonzero section frequency.

The [cut procedure](check_nine648.py) at 664 leaves only the following alternatives. It uses the same hypotheses as at 648, including divisibility and the Kasami–Tokura forms. For δ(x)+δ(y) plus a quadratic or lower correction and j extra bits, recall that a nonzero sign sum has the form 2^(j−k)s. Here k counts split pairs of extra bits, and s is a six-bit sign sum on an affine flat cut out by the remaining couplings. A nonconstant coupling repeats the magnitude at a nonzero frequency since its slope is constant on that flat.

* **m=312, r=136.** The third cut leaves only r₂=56 of disjoint-triples type. The parallel eight-bit section has weight 80 and sign sum 96. One pair would need s=48>36. Without a pair we need s=24, absent on the whole six-space. A coupling therefore repeats 96 at a nonzero frequency, exceeding the nine-bit peak 2·136−4·56=48.
* **m=296, r=112.** The lightest ten-bit section U splits into disjoint triples and a parallel word of sign sum 144. The only option is one pair, no coupling and s=36. All six-bit corrections giving sum 36 are translates of δ(x)+δ(y). The checker verifies this among all 2²² quadratic or lower corrections. Translating the triple variables on the parallel section is an affine shear. Thus U=δ(x)+δ(y)+u z₁z₂ with one unused bit.

  The other ten-bit section W differs from U by a word of degree at most two and has sign sum 288. It must ignore the same unused bit. Otherwise the coefficient of that bit would be a nonconstant affine form, repeating 288 at a nonzero frequency by summation in that bit, or the constant one, giving zero sum. The allowed nonconstant peak is 2·664−4·296=144.

  Descend to nine bits. Now W has sum 144. At the frequency u the magnitude for U is 72, already the full joint allowance after halving. Hence W has zero coefficient there and both its u sections have sum 72. Exactly one lacks the pair z₁z₂ since W+U has degree at most two. That section has sum four times a sign sum on a flat of dimension at least four. This is a multiple of sixteen by cubic divisibility, impossible.
* **m=224.** The lightest section is δ(x)+δ(y). The parallel sign sum is 144 with j=4. The only option is two pairs and s=36. The same translation removes the residual correction, giving the displayed T. Direct transformation verifies weight 664 and maximum nonconstant magnitude 432, so this type really occurs.

## Phase exclusion

The [orbit enumeration](phase664gen.md) gives 66,840 masks. Use [the phase bounds](phase576.md). The dual Ξ of the third divided power of the cubic part has rank four, since the only products of three disjoint triples use both triples x,y and one of the two terms of uQ. The [Gram bound](upper968.md) gives b≥6, and the [nine-flat bound](../spectral/cubic.md) gives c≥80. We do not need the [stronger bound b≥24](inactive664.md). Hence the even d₀ is at least 296. For each d₀ the two allowances are

    b ≤ floor((4d₀−1166)/3),   240 ≤ e ≤ floor(S(1024+d₀/2)/32)−128−4d₀,

where S(j) sums the j largest absolute Walsh coefficients of the phase sign. The upper bound on e decreases by the Parseval argument of the phase bounds. At d₀=296 it leaves 66,803 masks. The checker recomputes every spectrum independently in NumPy.

Take the 49 inactive eight-flats given by

    u=0,   a·x=1,   b′·y=1,   a,b′ nonzero three-bit masks.

No point belongs to more than sixteen. For each budget step apply the [individual and pair comparisons](high640.md) on the eight translates of each flat. Specifically, the individual floors on the inactive weight must each be at most b and their sum at most 16b. If a mask survives, the largest cap e passing this test must also reach the pair lower bound on every cut. These are the same routines used in the [656 comparison](check_high656hi.py). The only remaining mask is **52810918136064**, with pair lower bound 552 and largest allowed e of 577.

On 36 cuts of this mask all eight ranks are six. Including the [rank-six refinements](high640.md) now contradicts incidence in every remaining step.

| b cap | e cap | Sum of inactive floors | 16 times b cap |
|---:|---:|---:|---:|
|40|577|1072|640|
|43|570|1312|688|
|46|563|1312|736|
|48|556|1312|768|

Run [verify_664.sh](verify_664.sh) with NumPy 2 and GNU C++17 to reproduce the [generator counts](phase664gen_checks.txt) and [phase transcript](664_checks.txt). The [checker](check_664.py) uses the cut routine from the proof at 648. Running that earlier proof also checks the underlying tables.
