# Excluding weights 384 and 532 in the twelve-variable problem

**Subsequent work.** The [new proof guide](next.md) supersedes the remaining-case lists here.

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Short summary](../Boundary.pdf) · [Combined check](verify_boundary.sh) · [Verification log](boundary_checks.txt) · [Earlier reductions](progress.md)

For balanced Boolean functions on twelve bits, nonlinearity at least 2012 means Walsh peak at most 72. This computer-assisted proof draft rules out two families of necessary profiles for such a function. The weights concern different auxiliary Boolean words. The existence question remains open.

## Degree nine

In the [degree-nine normalization](cubicfactor.md) the word Y=W/8 has linear parity and T=Y₀/2 modulo two on the even half is cubic. The [earlier projection](cosets.md) left 266 rows for wt T=384. Here T=z(u₁u₂+u₃u₄) in affine coordinates. The two odd phase sections have rank-eight quadratic polars U,V. Let s be their common radical dimension and a the weight of the first even correction.

| Rows | Condition | Reason for exclusion |
|---:|---|---|
| 30 | s=2 | [Contractions and a strengthened pair moment](common384.md) |
| 2 | s=1, a≤64 | [Fourier energy on six active sections](active384.md) |
| 234 | s=1, a>64 | [Quartic restrictions and affine plane incidences](transverse384.md) |

The last group splits as 170, 58 and 6 according to the upper bound on the inactive weight. For the largest values of that bound the proof uses all 15 isotropic plane directions on four bits. All 266 rows are excluded. Combining with the [weight-256 proof](cubicflat.md), the [two-section estimates](cubicfactor.md) and [factored weight 448](cosets.md), the only type below 512 still to consider is

    T = x₁x₂x₃ + x₄x₅x₆,    wt T=448

up to affine change of inputs. Its two three-coordinate blocks do not share variables. The cases from 512 upward have not been exhausted.

## Degree eleven

Use the [rank-ten normalization](allranks.md). Write t=wt T and w=wt J. The [unique model at w=532](boundary532.md) has L=Δ_z J=e₁e₂. The [balanced case](cells532.md) has already been excluded. We prove that both t=992 and t=1056 are impossible at w=532. The two cases are treated simultaneously.

Let M=Δ_z F. Since M+L is affine we can split according to whether M depends on the eight y coordinates. The [label-only proof](biascells.md) covers wt M=256 or 768. In the remaining case M=L+β(e)+v·y, v nonzero, wt M=512. In the [switching notation](switch532.md) the local n is t/2 and the local t denotes wt(T+M) on ten bits. Write d for the weight of the X difference correction D on M=0, and H for the Z correction difference. The cubic minimum and gap give the exhaustive split below.

| Condition in the switching case | Proof |
|---|---|
| d=0, any H | [Section polars and the two sparse spectra](switch.md) |
| d>0, H=0 | [Two weighted Walsh tests](dswitch.md) |
| d>0, wt H=128, projection onto one or two labels | [Affine restrictions](anchor.md) |
| d>0, wt H=128, all four labels, v outside the normal space | [Five-flat sections and a lower bound on the transform cost](anchor.md) |
| d>0, wt H=128, all four labels, v in the normal space | [One exceptional label and the difference test](full532.md) |
| d>0, wt H≥192 | [Projection of the support and the shared cubic](switch_high.md) |

For d>0 the overlap term in the charge is 32(I−j) after taking out 224(c−j)+192d. In the final large-H comparison it matters that W≥49. In the four-label comparison with v in the normal space, 254 residual comparisons require a separate signed difference transform.

Together with the [gap at 540](gap540.md) the bounds now read as follows. Entries are necessary conditions, with steps of four for general w and eight for fixed J along the radical.

| t | General w | If Δ_z J=0 |
|---:|---|---|
| 992 | 536 or 544–948 | 536–648 |
| 1024 | 544–800 | 544–576 |
| 1056 | 536 or 544–984 | 536–680 |

The first remaining boundary consists of t=992 or 1056 at w=536. Here J is independent of z and comes from the [unique weight-268 class](b536.md) on ten bits. The [degree-ten cases](progress.md) are unchanged.

## Reproduction and scope

Run these commands from the project root with Python 3.10 or later, NumPy, Bash and GNU C++17. Assertions must be enabled.

    python3 degree11/check_cosets.py
    bash degree11/verify_boundary.sh > /tmp/boundary.txt
    diff -u degree11/boundary_checks.txt /tmp/boundary.txt

The first command recovers the 236+30 count. The script repeats the finite comparisons of this installment, including the eight-bit syndrome test used in the label-only proof. The comparison multipliers in biascells.json are checked using integer arithmetic. Earlier results have [separate checks](verify_progress.sh). The scripts check the enumerations and inequalities. The analytic reductions still need independent mathematical review.
