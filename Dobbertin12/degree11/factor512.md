# No affine factor of the whole cubic residue, at any weight

In the [degree-nine setting](planes448.md), suppose T vanishes on an affine hyperplane. The case wt T<512 was [excluded earlier](last448.md). For larger weights write T=zR where R is quadratic on ten bits with nonzero polar, with no restriction on its affine part. Use the [two-section comparison](cubicfactor.md) with a=wt(B on z=0) and d,e the two weights of C, ordered by the half-ranks i≥j of their phase polars U,V. We can use the weaker bounds

    d₀≥225+3a/4,        d₁≥3(d+e)/4+z₁.

Since U+V is the nonzero polar of R, d=e=0 is impossible when i≥3. Indeed it would imply Γ(U)=Γ(V), determining U=V at this rank. The [short enumeration](check_factor512.py) retains just the rank-pair tests, the defect and zero bounds, and this nonvanishing test. The only two rows have ranks eight and eight with disjoint supports.

| a | d | e | Minimum z₁ |
|---:|---:|---:|---:|
|160|64|64|30|
|184|0|64|55|

In the second row Γ(U)+Γ(V) must be a volume by the quartic minimum. If U+V has rank at least four, the [hyperplane argument](cubicfactor.md) shows this sum has no linear factor. At rank two write U+V=p∧q. Then

    Γ(U)+Γ(V)=p∧q∧U.

In the quotient by p,q the image of U has rank at least four, so this is again not a volume.

In the first row both pairs are light in the [rank-eight comparison](cubicflat.md). Therefore the [four-point projection](cosets.md) gives

    56η ≥ 1536−4z₁,    η=2(480−d₀−d₁) ≤ 2(480−225−120−96−z₁).

At z₁=30 the left side is at most 1008 while the right side is 1416. Increasing z₁ only widens the gap. Thus no such T exists.

This rules out an affine factor of the full word T. Its homogeneous cubic part alone could still have a linear factor.

In particular the support of T affinely spans the full space. Nor can a hyperplane be entirely contained in its support, since the [upper bound](../spectral/odd.md) is 1016. Equivalently every affine hyperplane meets both levels.
