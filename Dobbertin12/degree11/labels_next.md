# Six labels at u=512 in the biased varying case

At rank ten in degree eleven and w=544 with J varying along the radical, **the combination wt(q+M)=512 and wt M=640 is impossible**. Here q is the biased parity on the ten core bits and M=Δ_z F. A nonzero slope of M in the six y bits would give weight 512, so M uses only the four label bits e.

## Setup

Use the [label calculation](label544.md) and its independent translations, normalizing

    L=[wt e=0,3,4],   δ=[e=1111],   A=[wt y=0,5,6],   Q=⌈wt y/2⌉ mod 2,
    B=A+LQ+δ,   J=B+zL,   M=1+L,   R=q+M=Q+α.

Here α is nonconstant affine. The six labels of L=1 form an affine circuit, so every permutation extends to an affine automorphism. For n=wt q equal to 496 or 528, there are two or four α ones on this circuit, respectively. We can take α=e₁+1 or e₁ respectively when testing the X channels, since the only use of the δ position in those tests is that it lies inside the circuit. The Z estimates either precede this change or use only multiplicities.

Use the definitions in the [switching calculation](switch544.md) with ℓ=1. In particular

    V=(Z−Z*)/8,    H=V₀+V₁,    D=(X₁−X₀−4M)/8,    K=F₀+M+D+LR

modulo two. The same lift proof gives H cubic or lower, D+H+δ+Lα and K+A+H quadratic or lower, and F₀+B quadratic or lower. Put k=wt(F₀ on q=M=0), p=wt(K on q=M=1), d=wt(D on M=0), i=wt(DF₀ on q=M=0), W=wt(V on J=0). Throughout, hats indicate unnormalized transforms. With U=q(1−M)(−1)^F₀ the [pair costs](switch532.md) give

    Δ = 64 |supp U| − 4 Σ(|hat U|−16)₊,
    224(k+p)+192(d−i)+192W+Δ ≤ C = 152n+63232−112·544−16·640−96·512.

Thus C=18304 or 23168. On each L=0 label, Wₑ is at least the weight of Hₑ outside A and hence at least half its weight, by the [six-bit bound](r10pairs.md) applied to A+Hₑ. Each contribution to k or p on its label is odd by taking the top coefficient of the product with the indicator of Q=α. In both products this is the top coefficient of AQ, which is one.

## Two six-bit tests

The [checker](check_labels_next.cpp) takes all 32768 quadratic parts g in y, represented by homogeneous square-free quadratics. Let μ₀,μ₁ be the respective minimum weights of A+g plus affine corrections on Q=0,1. The following table follows by testing all 128 corrections.

| Number of parts | (μ₀,μ₁) | Minimizers on the two levels | Minimum penalty for a nonminimizer |
|---:|---:|---:|---:|
| 2 | (1,7) | 1,8 | 14,6 |
| 112 | (5,3) | 1,1 | 6,6 |

All others have μ₀≥7, μ₁≥5 and μ₀+μ₁≥14. Adding Q to the correction preserves both minima. Thus k≥18 or 22 according to n, because k uses a common g after removing LQ. If H has no pure y cubic, then p≥22 or 18, by the individual bounds one and three on the two levels.

For a fixed y frequency, the six label contributions to the transform of U have magnitudes in

    {2,6,10,14,18,22,26,34}.

This follows from the same enumeration, now recording the absolute signed correlations on both levels. The sixteen label characters and their negatives induce all 32 sign choices of one fixed parity on the circuit. For each of the 1716 nondecreasing six-tuples of these magnitudes and each parity, form their signed sums x and compute

    (1/2) Σ (x²−64(|x|−16)₊).

It is at least 384, strictly so if any entry is 22 or 26. By Parseval Δ is the sum of the 64 such expressions divided by sixteen, so Δ≥1536. This is strict if k uses a part of type (5,3), since on each label at least one y frequency has magnitude 26 or 22. Use C−1536=16768 or 21632 for the other charges.

## The y polars vanish

A nonzero pure y cubic of H is shared by D. This gives d≥48 and W≥40 by minimum distance. Using i≤k gives the cost floor

    192(d+W)+32k+224p.

This exceeds 16768 for n=496 even with p≥10. For n=528, W≥50 is likewise impossible. Thus some Hₑ on L=0 has weight four outside A and total weight eight. It indicates an affine three-flat, the affine span of four points of the eight-point circuit A. Permuting the seven positions of (y,parity y) preserves A,Q and is transitive on the seven nonzero points as the full symmetric group. The two sets of representatives, written as six-bit integers, are {0,63,31,47} and {63,31,47,55}. For each flat indicator h the checker verifies that A+h plus an arbitrary quadratic or lower word has weight at least three on Q=1. Since this fixes the cubic part on every label, p≥18. The floor becomes at least

    192·88+32·22+224·18=21632.

Equality needs k=22, hence type (5,3), contradicting strictness for Δ.

Now D and H are quadratic or lower in y with polars affine in e, differing by a constant. A nonzero polar of D on a circuit label costs at least 16 in d. A nonzero polar of H off the circuit costs at least 11 in W. Indeed weight sixteen gives a four-flat containing at most five circuit points of A, and the next weight is at least 24. A constant nonzero polar of D or H gives d≥96 or W≥110, impossible by the floor above.

If the polars vary, they are nonzero on at least two circuit labels for D and at least four other labels for H since a nonconstant affine bit has two or four circuit ones. This gives d≥32, W≥44 and rules out n=496. At n=528 three nonzero D polars or six nonzero H polars on the respective sets would exceed the allowance. The affine map giving the D polar therefore has rank one, since a plane contains at most three circuit points. For a nonconstant affine bit β with two circuit ones, the respective polars are βP and (1+β)P. Indeed any other constant difference gives H nonzero on at least six labels outside the circuit.

Let j count the α ones among the two affected circuit labels β=1. Among the four labels with β=0 outside the circuit let x count the α ones. Then x=4,1,2 for j=0,1,2 respectively, by intersecting the affine hyperplanes. Use r and s for lower bounds on the minimum pairs for g and g+P, each either (1,7) or (5,3) by the table. Then

    k₀ ≥ j r₀+(4−j) r₁,      k₁ ≥ (2−j) r₀+j r₁,
    p ≥ (4−x)r₀+x r₁+(2+x)s₀+(4−x)s₁,

where k₀,k₁ refer to β=0,1. The p estimate uses H since K+A+H is quadratic and, on each label, K differs from F₀+D by a constant and a multiple of Q. Charge 224k₀ on the unaffected labels and 32k₁+192·32 on the affected ones. In the twelve choices the minimum of

    192·76 + 224(k₀+p)+32k₁

is 21632, only at j=0, r=(5,3), s=(1,7). Equality requires the actual (5,3) type, again impossible.

## Affine sections

Now all counted words use a common g up to multiples of Q. Hence k+p≥64 and W≤38. At most one H section outside L can be nonzero, since each costs at least 24. Suppose D is nonzero on h circuit labels. Each costs at least 32 in d. Replacing each unaffected k contribution and every p contribution by the corresponding minimum from a dominated pair in the table gives at least 64−7h. Consequently

    192·32h+224(64−7h) ≤ 21632.

This excludes h≥2. For h=1 it also precludes a constant-one section there, or a nonzero H outside L by adding 192·24. In that case every y slope bit of H is quadratic in e and supported on L, so is zero or L by the [four-bit test](switch544.md). The slope of D differs by an affine map. On the circuit each slope bit then has even parity, impossible with a single nonconstant D section. Thus d=0.

Each slope bit of H now has even parity on the circuit, hence also outside it by degree. It cannot occur on only one outside label. A constant-one H section outside would cost 56, so H vanishes there. As above its slope bits are multiples of L. Since the D slope vanishes on the circuit and differs from the H slope by an affine map, it is M times a constant vector. In particular on M=1 the sign (−1)^F₀ differs from (−1)^K by a character, an overall sign and a quadratic sign in e. Indeed D+H+δ+Lα is quadratic or lower and H,δ,L vanish there.

## Finite comparison

For n=496 the checker allows the six independent affine corrections of A+g counted in k and uses the minimum possible p for g. It keeps only 224(k+p)+1536≤18304. The sign in U is obtained by evaluating these corrections on Q≠α up to a common minus sign from LQ. In all 26000 comparisons the minimum 224(k+p)+Δ is 18784.

For n=528 write Kₑ=A+g+λ(e)·y+cₑ. The slope map is affine plus M times a constant vector, by the formula for K and the slope of D. On the circuit K=F₀+R, so these words give all k+p contributions and the sign of U up to negation. We require k+p≤96, hence g belongs to the two rows of the table. In type (5,3) the slope agreeing with the two preferred slopes according to α is affine. A nonzero discrepancy costs at least 6·6 extra since any nonzero affine bit plus a multiple of M weighs at least six. Thus all slopes agree.

In type (1,7) at most two of the eight α=0 slopes differ from the preferred one. On that three-flat M has polar rank two. A nonzero scalar discrepancy with such small support has weight two and includes M. Hence if the vector discrepancy is nonempty, exactly two labels have the same nonzero vector discrepancy, which is the coefficient of M. If it is empty this coefficient is zero. On α=1 every slope must be minimizing. Indeed after two misses only four units of excess remain, and with no misses the slope is constant on α=1. The checker tries the two exceptional labels and their vector or no exceptions, checks affinity after removing the M term, then chooses the slope at one label of α=1. These choices determine the other slopes. Constants on all labels are arbitrary within budget.

Of 2944 records, 256 need a [refined even test](dswitch.md) with D=0, and 192 need an [odd test](switch532.md) for all 64 quadratic parts P on e. The latter uses signs (−1)^(K+P) on q=M=1 by the character invariance above. All comparisons use the integer routine [dual](channel532.hpp). After 12288 odd tests, 192 records including repetitions remain. The checker verifies on the whole ten-bit space that each has

    K=A+α l+bR,

with b a bit and l zero, a y coordinate or the parity of y.

## A simultaneous test on the remaining records

A linear substitution in y preserves Q,l and changes A by Ql. For a coordinate l, toggle the other five bits by l. For the parity bit, toggle all six by l. These claims are checked on the 64 points. After this substitution K=A+R(l+b). Multiply X by (−1)^(l+b), preserving absolute transform data. Under multiplication by a character with sign bit h, F₀ changes by qh and D by Mh, so K changes by Rh. Thus K=A. On M=1 the sign of F₀ still differs from that of K by the same P up to an affine sign. The simultaneous test uses only magnitudes of the transform of the sign of q in the Z comparison, so separate character shifts have no effect.

Form the class index j=q+2M+4k′ in integers with k′=F₀=A+q on M=0 and k′=K=A on M=1. On M=1 interchange X₀,X₁ wherever F₀=1, calling the resulting entries x₀,x₁. Their sum v is unchanged and the difference u is multiplied by (−1)^F₀ there. Locally they satisfy, for f=(1−M)k′,

    x₀ ≡ 2q+4f,   x₁ ≡ 2q+4(f+M)  modulo eight,
    x₁−x₀ ≡ 4M+8M(1−k′)  modulo sixteen.

The last identity follows by reversing the original difference at a swap and using D=0 on M=0. Let c,d′ be the sum and difference of the two Z entries after multiplying by (−1)^q in their own coordinates. Put

    a=(212,−137,−197,−242,0,−954,620,−454),
    t=(0,0,−64,1389,0,0,−2842,1517).

By Parseval, each of Σ(v²+c²) and Σ(u²+d′²) equals 1024². By disjointness of the even spectra, and the odd magnitude bound, we require

    Σ(aⱼv+tⱼu+303c) ≤ Σ max(|hat(aⱼ)|,303·32) + Σ |hat(tⱼ(−1)^(k′+P))|.

Indeed the sum transform on either half before any pointwise swaps has entries zero or ±1024. The normalized q sign used on the Z side has unnormalized transform magnitudes 32. The odd test is supported on M=1, so the omitted affine modulation merely permutes its frequencies.

The routine finish computes a lower bound on the left by subtracting

    163(v²+c²)+174(u²+d′²)+86103 [x₀x₁=0]

pointwise, minimizing over each allowed pair, then adding back 337·1024²+86103 since balance supplies a zero of X. On Z it uses the residues 1+4J modulo eight and the bounds ±18. The lower bound exceeds the right by at least 3418631 on every remaining record. This completes the exclusion.

Compile the checker with GNU C++17 and optimization alongside channel532.hpp. All checks are integer comparisons. This argument only treats the six-label case of wt M=640 at u=512.
