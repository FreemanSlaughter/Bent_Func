# Zero common fourth part at elliptic ranks 8,6,2

This completes the [case T=0](elliptic862zero.md), using its notation and inequalities. The cases with D nonzero were treated there and in the [outside-space argument](elliptic862out.md). Take D=0. Then a≥184, b≥128. If either K or H_C is nonzero, it is cubic or lower and costs at least 128 in weight. Both cannot be nonzero by (1). The nonzero one has weight at most 177, hence exactly 128 by the minimum-weight gap. Thus n₀≥16. If K vanishes, the even indicator gives 32 by the degree-five minimum. If K is a flat, take a hyperplane through the origin avoiding it and use the same minimum on nine bits.

Consequently a+b≤341, so a≤213, b≤157. Then H_A is invariant on the radical of A by the [weight gap below 216](../degree11/r10b45.md), and H_B on the radical of B by the 176 difference bound. Only one remaining difference can contribute in (4), of rank at most two. Thus ζ_A=ζ_B and L≥64, impossible by (1).

We are left with K=H_C=0. The even and C zero indicators have common fifth part since C has rank two. Either both have weight at least 32 or the even one alone costs at least 64 by the origin condition. Therefore

    3(a+b)/4 + L + n_A+n_B ≤ 304,       a+b≤405.                  (6)

## A cost on B

If b=128 and n_B≤5 we claim

    Δ_B≥4,    and if Δ_B≤5 then δ_B=4 at one frequency.           (7)

Modulate the four slices by a common character so that q_B depends only on x. The weight forces H_B to use only x by the 176 bound. It occupies eight x labels spanning affine six-space as in [the T=0 proof](elliptic862zero.md). With w=(y,z) consider

    P_B = 1+(Y_B−r_B−4H_B)/8 mod 2.

Each term involving w has total degree at most five. Outside the eight labels, this word counts the n_B occurrences of Y_B=r_B. A coefficient of w degree at least three would be quadratic or lower in x, hence zero since it is supported on at most 8+5 labels. Thus all w sections have weight divisible by four by the quadratic weight formula.

On each occupied label x, let Z(x) be the sum of r_B Y_B over its sixteen points. Since r_B Y_B is 5 or −3, with the multiplicities divisible by four, the possible sums are 80,48,16,−16,−48. By inversion on the 64 frequencies of S_B,

    64−Z(x) = 4 r_B(x) Σ_p σ_B(p) δ_B(p) (−1)^(p·x),

where σ_B is the sign of the phase transform there. Hence Δ_B≥4, and for Δ_B≤5 the sum on the right after dividing by four has absolute value four, so Δ_B=4 by parity. Equality forces all contributing signed characters to agree on the eight occupied labels. Two distinct characters cannot do this since the labels span affine six-space. This proves (7).

## Equal slopes on A and B

If ζ_A=ζ_B, then L≥64. Thus a+b≤320, forcing a=184, b=128 by the rank-eight weight gap and the 176 bound on B followed by divisibility by sixteen. Both words ignore z, so all slopes coincide by (4). From (3) and (6) we have

    Δ_B/2 + 3.5 Δ_C + n_A+n_B ≤ 2.5.

By (7) one frequency has δ_B=4. There the four-sign rule gives δ_A=2. This cannot be the triple intersection since Δ_C=0. Off that intersection the pair sum of six instead of two adds two more units to (3), a contradiction.

## Unequal slopes on A and B

Suppose ζ_A≠ζ_B. For some z direction the sum in (4) is A or B, of rank at least six. If the difference of H_B has rank at least four, we have b≥192 and a≤213. Therefore H_A ignores z and this difference would have rank at least six, giving b≥224 and a+b≥408, impossible. If the difference of H_B has rank two then b≥176, while the rank-at-least-four difference of H_A forces a≥232 by the [eight-bit table comparison](elliptic_one.md) following its formula (6). This too exceeds 405. Thus the polar of the H_A difference is B or A.

It cannot be A. In the nine-bit quotient a rank-eight difference has weight at least 240. On its zero level the agreeing ones cost at least 40 more. Indeed on each of the two eight-dimensional translates the product of the level indicator with either H_A section has sixth part Γ(A)∧A and weight at least ten by the [degree-six Gram bound](../degree11/allranks.md). Count each agreeing one twice. This gives a≥280, too much.

Choose the direction as the first z coordinate. Thus

    Δ_{z₁} H_A = m(x) + λ(y,z₂),

where m has polar B and λ is linear. If λ is nonzero then the difference weighs 256. At each of the eight labels (y,z₂), the product of its zero-level indicator with the section of H_A at z₁=0 has sixth part Γ(B)∧B on x, hence odd weight. We therefore have a≥272, b≤133, so b=128 and (6) gives L+n_A+n_B≤4. Now (7) forces Δ_B≥4, leaving Δ_A=0. But this would give exactly one H_A point per four-point row by (2) and its derivation, impossible at a≥272.

So λ vanishes and m has weight 28, since weight 36 would give a≥288. At every point (x,y) with m=1 exactly two of the four entries of H_A are one. In particular a≥224.

## Correlation of the row sums with the switching quadratic

Normalize r_A to ignore z by a common modulation. Use the row sums R of G in [the positive-weight proof](elliptic862.md). We have R≥2 wherever m=1, hence

    Σ_{m=1} R ≥ 224,       Σ R = 256+8l,       l=Δ_A/2.

Also Σ(−1)^m(R−1)≥0. To see this, inversion on S_A gives

    4(R−1)(x,y)=r_A(x,y) Σ_ξ σ_A(ξ) δ_A(ξ) (−1)^(ξ·(x,y)).

The transform of r_A(−1)^m is supported on a four-point set. On it its sign equals σ_A. Indeed r_A factors as a quadratic sign on y and the sign of m times an affine character on x. The x frequency selected by the latter character has the required sign precisely because the sum of (−1)^m is positive. Correlating the displayed equation with (−1)^m therefore yields the claimed inequality by δ_A≥0.

The signed sum of (−1)^m over the eight coordinates is 32. Thus

    256+8l ≥ 32+2·224=480,

forcing l≥28. Now (6) gives a+b≤368. Yet a≥240. In addition to the 224 disagreements the same odd-weight product argument as above supplies two agreeing ones on each of the eight labels (y,z₂). Hence b=128, and equality in (6) forces n_B=Δ_B=0, contrary to (7).

This eliminates the final case of elliptic parity with odd phase ranks (8,6,2).
