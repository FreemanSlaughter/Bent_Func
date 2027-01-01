# Balanced 532 with V zero and H₀ equal to Q on S

This finishes the case remaining in [the four-section calculation](cells532.md). Keep its notation, including P=0, S={e=11}, L=[e=11], b=M+L, q=Q+L+η and γ=(−1)^Q. The equality H₀=Q is on S. Both H and H₀ vanish elsewhere. Since H is zero or L and H₀=H+qL, the affine term η depends only on e.

## Recovering the correction π

We have j=0 and U′=K+bQ quadratic or lower, with K=D+A. Consequently the binary sum of the four D sections is constant. In the [tuple representation](check_cells532.py) the common part and the two copies, if present, of the complementary quadratic cancel in that sum. Hence the four eight-bit linear masks must sum to zero. Filtering by j and this necessary condition leaves 235 of the 18990 tuples, including 113 mixed tuples.

Enumerate all distinct assignments to e=00,10,01,11. In the mixed case b=x₁, so the two labels with x₁=0 have the same polar. Allow either orientation of the two polars. There are 1378 assignments. By (4) of the four-section calculation,

    π ≡ δ + bA(1+Q) + (A+Q+bQ)U′ + Γ(pol U′)        modulo cubics.

The right hand side is equivariant modulo cubics under the ten-position permutations used in that calculation. From the [boundary calculation](boundary532.md), wt π≤45 since H vanishes off S and P=0. Thus each third derivative in three distinct variables of the unknown cubic can be determined by majority. At most 8·45<512 of the 1024 entries are corrupted. Remove the cubic terms and descend to degree zero. This recovers the unique possible π whenever one exists at that weight. The [checker](check_cells532zero.py) uses one entry per coordinate flat, giving the same majority. There are 382 assignments with a recovered word of weight at most 45.

## The two slice sums

In the refined comparison with V=0 and multiplicities (36,84,0), impose both recovered weights wt D and wt π as equalities. Let m be the total from the [boundary reduction](boundary532.md) and let n be the binary word (γl−4)/16 modulo two on S. It is defined because (l−4)/8 mod 2 equals H₀=Q there. Signing a,i by (−1)^b for the comparison preserves the bit N since v−2+4M is then replaced by (−1)^b(v−2+4M). The remaining rows are justified in the four-section calculation. The [integer multipliers](cells532zero.json) give these bounds.

| wt D | wt π | Assignments | Upper bound on m | Upper bound on wt n given m=0 |
|---:|---:|---:|---:|---:|
| 184 | 4 | 1 | 63 | 80 |
| 264 | 28 | 1 | 55 | 30 |
| 280 | 20 | 47 | 48 | 52 |
| 296 | 12 | 1 | 63 | 73 |
| 360 | 36 | 1 | 39 | 3 |
| 376 | 36 | 330 | 42 | 5 |
| 392 | 28 | 1 | 50 | 44 |

The boundary reduction gives m=0 or 64, so m=0. Thus N vanishes and N′ is cubic or lower supported on S, hence affine on S. There Z₀+Z₁=(−1)^q l=(−1)^H γl, so N′=n+H on S. In particular n is affine there, and the last column forces n=0.

## A norm contradiction

Write λ=(−1)^η and σ=(−1)^z. For the integer word

    f = 1−4D+8π(2D−1)

the choice −7 at D=0, π=1 keeps |f|≤7. Since N=0 and π is the next bit of a,

    (−1)^M v ≡ 2,   (−1)^M u = (−1)^M (2a−v) ≡ 2f       (mod 32).

Also Z₀+Z₁≡−4λL modulo 32 by n=0 and the vanishing of N′ outside S. The equality V=0 gives Z₀≡(−1)^q G=λ(−d₈−2L) modulo sixteen. Using X₀−X₁=−(−1)^q u gives the congruences

    X ≡ X⁎ = (−1)^M − σλ(−1)^(Q+b) f,
    Z ≡ Z⁎ = −σλd₈ − 2λL                              (mod 16).

For unnormalized ten-bit transforms, the checker verifies in every assignment

    Σ max(|hat((−1)^(Q+b) f)|, |hat d₈|) ≤ Σ (f²+d₈²).             (5)

The right side minus the left is 1024 in ten assignments of weights (376,36) and zero otherwise. To see that (5) is valid in the original coordinates, a permutation of the ten positions acts linearly on y. When its image requires complementation to restore the final zero position, the even-set size changes from k to 10−k. Thus d₈ changes sign and Q changes by one together. The bit selecting complementation is linear. The two transforms in (5) therefore undergo the same permutation of frequencies and common frequency shift. The common factor λ in the odd parts of X⁎,Z⁎ likewise only shifts frequencies.

Use normalized eleven-bit transforms for the last step. At each frequency precisely one of the transforms of X,Z is nonzero, of magnitude 1/2. For the four frequencies of the z-even terms of X⁎,Z⁎, both magnitudes are 1/2, since M differs from L by a linear term and λ is a signed character of e. All other even coefficients vanish. For the z-odd terms, divide (5) by 1024. Adding the two bounds shows that twice the mean of XX⁎+ZZ⁎ is at most the mean of X⁎²+Z⁎². Parseval now gives

    mean ((X−X⁎)²+(Z−Z⁎)²) ≥ mean (X²+Z²) = 512.

Yet |X⁎|≤8, |Z⁎|≤7, |X|≤18 and |Z|≤17. Both differences are multiples of sixteen of magnitude below 32, so each square is at most 256. At a zero of X the first square is zero. Such a point exists by balance, making the mean strictly less than 512.

For verification run `python3 check_cells532zero.py FILE.surv` after `python3 check_cells532.py FILE` with assertions enabled.
