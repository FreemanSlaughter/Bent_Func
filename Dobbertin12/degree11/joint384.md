# The case H=0 at u=384

Take the [six-bit and four-bit coordinates](label384.md), with Q of weight six. For the two biased weights t=2n the argument there extends to

    M=L+ℓ(y),      q=M+Q,      m=wt M,

where ℓ is affine. In fact q+M has polar that of Q, so bias forces independence of e. Translate the X half in y to normalize q+M and then in e to remove any e slope of M relative to L, using [common modulation](label544.md). We keep the letter T here for F₀+B, a quadratic or lower word. Let χ be the sign of ℓ, and keep Z*, V, H, P, D, E and Δ as in the label calculation. The same difference formula with ℓ in place of b holds because 4M+4χR equals 4ℓ+8(L+S) modulo sixteen. The integer lift of 4ℓ is quadratic or lower modulo sixteen. Thus P+H is quadratic or lower.

The [paired inequality](switch532.md), with all transforms unnormalized, gives

    32 E + Δ + 192 max(0,W−1) ≤ 32 C,
    C=(152n+63232−112·548−16m−96·384)/32,

where W counts V on J=0. Only one position of Z* can be exceptional. We have Δ≥1536 by the [four-bit proof](u640.md), equally valid for the complement of its Q. The six-label set here is a circuit. We call the other ten labels ordinary.

| n | m | ℓ after relabeling | C |
|---:|---:|---|---:|
|496|448|0|1038|
|528|576|1|1126|
|496|512|y₁|1006|
|528|512|1+y₁|1158|

Every permutation of the six circuit labels extends to an affine transformation, since any five are an affine basis with the sixth their sum. A nonconstant ℓ takes value zero on two or four of the six. The value of n fixes which. Thus we may order these labels as shown, keeping track of the image of the distinguished label of A. The function dᵧ equals one at ordinary labels, three at the distinguished label and minus one at the other five.

## Eliminating the e variables of P

Suppose H=0. For constant ℓ this step is [proved separately](label384.md). Otherwise let a=6,4 at n=496,528 respectively, the number of ordinary labels with ℓ=0. Denote the e polars of T and P by g and j. Write μₗ and νₗ as in the label calculation, on L=l for the first and with M=L+l for the second. Put

    f(g)=4[a μ₀(g)+(10−a) μ₁(g)],
    d(g)=3[a μ₀(g)+(10−a) μ₁(g)]+6[(8−a) μ₀(g)+(a−2) μ₁(g)],
    p(j)=a ν₀(j)+(10−a) ν₁(j).

From E=4k+3d₀+6d₁+3p₀+7p₁ we need f(g)+d(g+j)+p(j)≤C−48. The [table calculation](check_mix384.py) even allows six additional units. No j≠0 qualifies.

A nonzero affine family of e slopes of P hits at least four ordinary labels. At each such label with ℓ=l the affine word P has 32 ones, of which r are on L=l. The weight cost 224−4r is at least 144+16l. Moreover the two slopes of F₀ and D relative to S+g on L=l are different. Add three times the gap between the two cheapest distinct slopes to this lower bound. Adding four times the least of the resulting costs to f(g)+d(g) leaves no g at n=496 and 114 at n=528. On the latter, try each nonconstant affine P and each affine addition to S+g for F₀ locally. Minimize

    224−4r+4 wt(F₀ on L=l)+3 wt(F₀+P on L=l)−7 μₗ(g).

The base plus four times this minimum is at least 1134, exceeding 1116. This proves P=P(y).

## Enumerating the signs

Write

    T+P=g(e)+a(y)·e+c(y),

now using g for a homogeneous representative. The slope map a is affine and c has degree at most two. On M=0, D=S+T+P. For every y let bᵧ be its weight there. On a circuit label E costs 6bᵧ. At an ordinary label E costs 7bᵧ if P=0, or 448−bᵧ if P=1 by the identity above. In particular each mark P=1 costs at least 412, and the unmarked price is always a lower bound. Try every subset of at most two ordinary marks.

The [enumerator](check_joint384.cpp) uses 54 representatives of g under the seven-point action in the [flat calculation](flat548.md). It traverses orbits using transpositions of the sum of the six units with each unit in coordinates centered at 111111. The affine changes to g are absorbed in a,c. On each y₁ level the eight slopes have image a coset of a common r-space, each element repeated 8/2ʳ times. For r=0 through 3, build every subspace by successive extensions adjoining the least element outside the previous span in the desired space. Try both cosets independently. For each coset charge the eight cheapest-sign costs six times, adding the smallest six on the first level and four on the other for the ordinary labels. Keep only pairs meeting C−48. Try all surjective linear maps from the remaining three y bits onto that r-space and both offsets. Order slopes on the circuit within equal ℓ by its permutation symmetry. Try both constants at each y within budget. The vector c must have even weight and zero sum of its supporting labels. These are precisely the five parity checks of the four-bit quadratic code.

Use the [weighted even and odd tests](dswitch.md) with coefficients 36−8D and 36−8P, respectively. On the odd test the sign exponent is S+T on ordinary labels. On the even test it is S+T+P plus A+P+ℓ on the circuit. Restrictions of affine words to the circuit are exactly the even-weight patterns. Thus only the parity of A+P matters there, which is one plus the number of ordinary marks modulo two since P is quadratic. This permits both the initial Δ pruning and the weighted test.

All records with marks fail. Now P=0 or Q. Indeed a nonzero quadratic or lower word on four bits supported on the circuit has even weight at least four. A weight-four word would be a plane, impossible since every proper subset of the circuit is affinely independent. Negating X and interchanging its z slices together replace T and P by T+Q and P+Q, preserving T+P. Take P=0. The resulting 10, 736, 68 and 1228 records, in table order, still need simultaneous tests against Z.

## Simultaneous test on the two halves

On eleven bits the normalized spectra of X and Z are disjoint with one value ±1/2 per frequency. For any real arrays a,b on these bits,

    1048576 = Σ(X²+Z²)
       ≤ Σ max(X²−aX) + Σ max(Z²−bZ) + ½ Σ max(|hat a|,|hat b|).      (1)

Take the first two maxima locally over the allowed pairs in z, adding both entries before maximizing. The last bound is Fourier inversion. The permitted pointwise residues are X≡2q+4F and Z≡Z* modulo eight, with |X|≤18 and |Z|≤17. For X also impose X₁−X₀≡4M+8D modulo sixteen, with D=S+T+M. For Z impose Z₁−Z₀≡Z*₁−Z*₀ modulo sixteen since H=0.

The [integer test](joint384.hpp) uses coefficients (p,r) multiplying the sum and difference of a pair. Thus the linear term is p(x₀+x₁)+r(x₀−x₁). The transformed coefficients in (1) are twice the ten-bit transforms of p and r in the two channels. A numerical splitting iteration proposes coefficients. The validator rounds them to multiples of 1/16384, maximizes over **all** permitted pairs afresh, and checks strict inequality in integers after clearing denominators. It does not assume numerical convergence or the correctness of a floating-point feasibility decision. All six possible locations of the distinguished circuit point are tested for every remaining record. None reaches 1048576. This excludes H=0.
