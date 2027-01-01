# Switching at 532 when D vanishes on M=0

Use the [switching notation](switch532.md). Assume d=0, so D vanishes on the zero level of M. This case is impossible at both biased weights.

## Structure of the corrections

Now c=k+b. On the whole Z half the sum of squares is at most

    524288 − 192 wt V + 512 + 7168.

Indeed (Z−Z*)/8 has absolute value at most two except for one possible value of magnitude three, because |Z|≤17 and |Z*|≤7, with only one position of magnitude seven. The sum of its squares is at most 4·2048−3 wt V+8. Expanding the squares gives the stated bound, since Z* has mean square 7/2 and normalized spectral absolute sum seven (ten y characters and four odd characters, all with magnitude one half), and the normalized Z coefficients have magnitude at most one half. For X, charging only the inactive baseline, the zero and the active K ones gives the upper bound

    524288 + 136n − 112(512+t−n)/2 − 256 − 224c.

The two bounds sum to at least 1048576. In particular if wt V≥192, c≤73,65,57 at t=480,512,544 respectively.

Choose v·y as one of the eight coordinates, denoting it by s, and write u for the other seven. Since D is cubic or lower and zero on M=0, we have

    D=M P(e,u),       P(e,u)=λ(e)·u+g(e),

where λ is affine. Indeed the coefficient P of s is quadratic or lower, and a pure quadratic term on u would contribute degree four in LP. Thus D is quadratic on each e section. Since D+H is quadratic, H is quadratic on each section too, and K is A plus such a word. The polar of Kₑ+A is affine in e, with differences of the form v∧(λ(e)+λ(e′)). The [checker](check_switch.cpp) confirms that on a level Q=0 the weight of A plus any quadratic correction is at least ten, and at least 24 unless that correction has polar zero or pol Q. On Q=1 it is at least twenty. This gives c≥40, hence wt V<240 by the energy bound. The minimum and weight gap in Reed–Muller codes, with the Kasami–Tokura weights below twice minimum distance, then give wt V in {0,128,192,224}.

## Zero H

When H vanishes, D is quadratic. In the expression above P must be affine and any u term would produce degree three in LP. Thus D=M P(e) with P affine on e. On M=1 the sign (−1)^D is an affine modulation.

Use the symmetry reduction of the setup. In the search we only need K=A plus a quadratic or lower word. On the four sections take a single polar on y and four affine corrections whose linear parts sum to zero. The charge bound 224c≤B(n,t) gives the three cutoffs 132,118,104. The enumeration gives 35 tuples, including two with c=40. For all others test all 2040 choices of ℓ with nonzero y slope, rejecting first by the value of n and then by Δ computed with U=R(1−M)(−1)^(K+L). There are 2660 comparisons requiring the difference-channel inequality, using S=(−1)^(K+1) on q=M=1, valid up to affine modulation by P. The checker finds an explicit integral mask for each. The choice of mask uses an iterative search, but the verification evaluates the inequality directly.

## The two tuples with c=40

Here α=0, and K=A or A+Q. The two corresponding y polars are fixed by the ten-position symmetry, so these assertions hold directly in the original centered coordinates. For the second possibility negate X, which adds q to F₀ and M to D, and therefore adds R to K. This negation is an overall signed character on the two halves. Now make D vanish by the shear z→z+P(e) on X, reversing the slice order where P=1. Use the same shear on Z with an additional constant P(11), preserving J since L is supported at e=11. The full transformation is affine on the frequency space, preserving both the coefficient divisibilities and a zero of X. This interchange adds D to F₀ and sets D to zero, so K is unchanged.

Now F₀=A+LQ+M and q=Q+M. With the notation of the setup define

    X*=χ(d₈+1)−2σM.

It agrees with X modulo eight. Indeed d₈+1 agrees with 2Q+4A, and multiplication by χ adds 4Qℓ modulo eight. Also X*+Z*=χ+σ(χ−1−4χL) has coefficients of order at least four divisible by sixteen. Both comparison words separately have this divisibility in orders at least five. Thus the two quotients (X−X*)/8 and (Z−Z*)/8 are quartic or lower modulo two, with sum cubic or lower. If the combined number a of odd values is positive, it is at least 256 by minimum distance.

X*,Z* each have ten common even and four common odd normalized spectral positions of magnitude one half. Indeed d₈ is minus one half times the sum of the constant, eight coordinate signs and their product, while the odd part of X* is −σ+σχ(−1)^L. Thus X* has an additional odd coefficient of magnitude one, distinct because v≠0. The combined mean square is eight. Disjointness bounds the combined inner product with X,Z by four. An absolute quotient value of three requires |X*|≥6 or |Z*|≥7. For X* there are at most forty possibilities (y weights 0,7,8 and at most one z for each y,e), for Z* at most one. Larger absolute values are impossible. With b₀ the combined number of zero quotient values and b₃ the number of absolute threes, the [square expansion](tenaff.md) gives

    2048 ≤ 2048 − 3a/8 − b₀/2 + b₃.

This is impossible if a>0. Otherwise b₃=0, and the zero of X forces X*=0 there by congruence modulo sixteen and |X*|≤6, again impossible.

## Nonzero H, one common polar

Since wt H≤wt V≤224, some e section of H is zero by the quadratic minimum of 64. Suppose first that all four section polars of K+A agree. Then the section polars of H agree, so are all zero. Consequently H has just one nonzero section, a nonconstant affine word of weight 128. The four affine corrections in K now have linear parts summing to a nonzero slope. The checker gives minimum c at least 88 in this case, by enumerating all such tuples to cutoffs 107,93,87 respectively. Thus wt V=128. Its support is an affine seven-flat by minimum distance and projects bijectively onto H, so it is a graph of an affine z.

At any section outside S={e=11}, J=A has weight 46 and W≥128−46 there if H is supported there. On S the word J equals A+Q+z. The unnormalized transform of the sign of A+Q has magnitude at most 68 by summing the nine y layers. Thus on the hyperplane of H, its distance to any affine z is at least (128−68)/2=30 by expanding the hyperplane indicator. Hence in both cases W≥30.

With 192·29 charged, the cutoffs on c become 107,93,80. The [checker](check_switch.cpp) treats the 1020 unordered tuples and all 2040 slopes and offsets of ℓ per tuple, discarding instances first by the value of n. None survives the even-channel test.

## Nonzero H, varying polars

The polar of Hₑ is an affine function of e attaining zero. Every difference has rank at most two, and there are either two or three sections with nonzero polar. At each such section outside S the weight must be at least 64. If the weight is 64 the support is a six-flat meeting A in at most (46+3·14)/4=22 points by the signed character sums of the indicator of A. Larger weights are at least 128. Each such outside section therefore costs at least 42 points of W. A nonzero section of zero polar outside S costs at least 82.

Two occupied outside sections would imply W≥84, so c≤61,47,33 at t=480,512,544. These are impossible. Indeed for t=480 at most two sections have polar of K+A equal to zero or pol Q (these two cannot occur simultaneously by the rank bound on differences), so c≥2·10+2·24=68. At the other two t values the bounds are at least 60 and 80 by the section minima. The same contradiction holds for a single outside section of weight at least 128 together with S, since its cost is at least 82, and W≥82 alone suffices.

Thus precisely one outside section of weight 64 and S are occupied, with identical nonzero polar there. The section on S has weight 64 or 128. Indeed a rank-two quadratic has weights 64,128,192 on eight bits and 192 would give a total exceeding 224.

On S, the contribution to W equals the weight of V₀+BH there. For H=0 at a point both V bits agree and exactly one J bit vanishes, and for H=1 the charge occurs precisely when V₀ differs from B. Choose two parallel affine six-flats of y on which H at S is respectively zero and one. This is possible for a product of two independent affine forms, and also for a balanced rank-two quadratic ab+c by taking a=0 and fixing c. On these flats the sum of the two restrictions of V₀+BH has the fourth part of B on their common direction. Indeed V₀ is quartic or lower and its fourth parts there cancel. The polar of Q restricts with rank at least four, so its divided square is nonzero. The sum has weight at least four. Consequently W≥46.

Charging 192·45 gives cutoffs 93,80,66. At least one section of K+A must have polar zero or pol Q. Otherwise the minima give 96,88,80. Adding R to K if necessary makes one polar zero. This change has no effect on c and only negates the even sign. The four polars now consist of two zeros and two copies of a fixed rank-two form whose image contains v. The checker reduces this form by the same ten-position action and tries all six placements, all independent affine corrections within the cutoffs and all three nonzero possibilities for v in the image, with the eight choices of β. It obtains 127 tuples before testing ℓ and no survivors of the even-channel bound.

## Reproduction

Compile check_switch.cpp with GNU C++17 and optimization in the same directory as check_cells532.cpp. Keep assertions enabled. The three comparisons use integer arithmetic only.
