# Restrictions in degrees nine, ten and eleven

For the exclusions at 512 and 544 and the elliptic triple (8,6,2), see the [updated proof guide](models.md). This page records the preceding stage.

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Next.pdf) · [Finite checks](verify_next.sh) · [Recorded output](next_checks.txt) · [Previous results](boundary.md)

For balanced Boolean functions on twelve bits, nonlinearity at least 2012 is equivalent to Walsh peak at most 72. This proof draft gives new necessary conditions for such a function. The unrestricted existence question remains open. Weights in different degrees refer to different auxiliary words.

## Degree nine

Let Y=W/8 and split its even and odd halves as Y₀,Y₁. The [earlier exclusion](frontier.md) forces the phase q=(Y₁−1)/2 modulo two to be cubic, with the same cubic part as T=Y₀/2 modulo two. We now obtain

    512 ≤ wt T ≤ 1016,    8 divides wt T.

Moreover T is nonconstant on every affine hyperplane. The upper bound comes from the [cubic estimates](../spectral/cubic.md), [minimum-weight exclusion](../spectral/minimum.md) and [odd-residue proof](../spectral/odd.md). The lower bound completes the [previous classification below 512](boundary.md).

* The [four-section comparison](planes448.md) takes the last type T=δ(x)+δ(y) for disjoint triples x,y. The 71 phase forms reduce to 44 by correlation, then five by comparing the restrictions on all 49 pairs of plane directions. A common-direction moment excludes one.
* The [remaining comparisons](last448.md) eliminate the other four. In particular, a nine-variable quartic with fourth part the divided square of a rank-six polar and weight below 88 must be invariant along the radical. One of the required sections violates this.
* The [affine-factor argument](factor512.md) works at every weight from 512 up. It concerns the full word T. The cubic part alone might have a linear factor.

At weight 512 the [six-section argument](split512.md) also rules out a linear factor of the cubic part. Taking a hyperplane of smallest intersection then gives [just two possible residue words](types512.md) up to affine equivalence,

    z ab + u cd + zu e,       z ab + u(ac+bd).

They use seven and six independent variables, respectively. What remains at this endpoint is to constrain q+T for these two words.

## Degree eleven

In the [rank-ten normalization](allranks.md), t is the weight of T and w is the weight of J. The latter counts original Walsh magnitudes 12, 20, 44 or 52. The [earlier cases](boundary.md), [balanced proof](b536.md), [gap at 540](gap540.md) and **[both biased cases at 536](biased536.md)** give the common bound w≥544.

| t | Possible range of w | If J ignores the radical |
|---:|---:|---:|
|992|544–948|552–648|
|1024|544–800|552–576|
|1056|544–984|552–680|

The general step is four, and the last column has step eight. The intervals are outer bounds.

1. For w=544 and J fixed along the radical, the [classification of quartics of weight 272](form272.md) matches 5,833,972 records, including repetitions, to three classes. The [two-channel exclusion](fixed544.md) rules out all three for every t.
2. With radical coordinate z, [one varying model](vary544.md) remains. It is J=B+zL with B=1+σ₃(x)+σ₄(x) on ten bits and L=1+σ₁(e)+σ₂(e) on the first four. Here σ denotes elementary symmetric polynomials.
3. At t=992 or 1056 put q=T on the ten-bit core and M=Δ_z F. The polar of q+M has rank six, giving weights 448, 512 or 576. The [label calculation](label544.md) and [switching calculation](switch544.md) jointly exclude 576 for every slope of M. The other two weights remain.
4. At t=1024 the [sum-channel calculation](bal544.md) forces P to occupy one entire 64-point section. H depends only on e, with support inside L=1. It occupies an odd number of the six labels there. The proof gives additional bounds on the next digits. Compatibility with a full Walsh spectrum is open.

## Degree ten

Suppose the parity of W/8 has polar rank two. The [hyperbolic case](../degree10/hyperbolic.md) was previously excluded. For the balanced and elliptic parities, **if every odd phase is quadratic or lower, at least two have polar rank at least six**.

* For elliptic parity the [last triple (8,4,4)](../degree10/elliptic844.md) leads to an inversion formula with one extra frequency incompatible with the residue modulo eight. We also exclude [(6,6,0), (6,6,2), (6,6,4)](../degree10/elliptic66.md) and [(8,6,0), (10,6,0), (10,6,2)](../degree10/elliptic106.md).
* For [balanced parity](../degree10/balanced_one.md) the argument uses a bound for the contribution from a rank-eight phase, followed by joint rank and fourth-degree constraints. If exactly two odd ranks reach six and at least one of the other ranks is below four, only odd ranks (2,4,6,6) paired with even ranks (4,2,0,0) remain.

These arguments leave other quadratic tuples, cubic phases and higher parity ranks open. The next small elliptic triple with two distinct large ranks is (8,6,2).

## Verification and scope

Run `bash degree11/verify_next.sh` from the repository root with Python 3.10 or newer, NumPy and GNU C++17. Compare standard output with [the log](next_checks.txt). The run uses inherited source files in this repository. It checks the new finite calculations, including the quartic classification and integer inequalities. The analytic reductions and the validity of prior lemmas require mathematical review. The earlier proof guides retain their original status statements.
