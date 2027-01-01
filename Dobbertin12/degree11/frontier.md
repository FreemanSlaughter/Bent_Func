# Dobbertin’s twelve-variable problem

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

The target is a balanced twelve-bit Boolean function whose Walsh peak is at most 72, equivalently nonlinearity at least 2012. The [known construction](../lower_bound.py) attains 2010. Existence at 2012 remains open here. The new exclusions are computer-assisted proof drafts subject to independent mathematical review.

## Main result in degree nine

A candidate of algebraic degree nine must have genuinely cubic odd phase. For Y=W/8, normalize Y modulo two to the last frequency bit. The phase is the Boolean function (Y₁−1)/2 modulo two on its odd half. We exclude every phase of degree at most two. No symmetry is assumed of the original function.

1. Start with the [coupled obstruction](../spectral/coupled.md), [degree-nine reduction](../spectral/degree9.md), [rank-two argument](../spectral/rank2.md) and [lower](../spectral/zero.md) and [upper](../spectral/upper.md) bounds.
2. The [ten-bit quartic calculation](quartic10.md) classifies the minimum and proves a gap. The same result restricts degree-eleven polar rank ten at all three parity weights.
3. A [moment and translation argument](phase10.md) forces a symmetric minimum on ten bits and reduces to 47 weight pairs.
4. The [twelve-point splitting argument](split10.md) excludes the entire range containing those pairs.

The cubic branch still has even-residue weight from 256 through 1016. At weight 256, [the earlier argument](../spectral/smallT.md) leaves two phase types. The [degree-ten hyperbolic](../degree10/hyperbolic.md) and [partial elliptic](../degree10/elliptic.md) exclusions are unchanged. Degrees at most eight were previously excluded.

## Degree eleven

**Subsequent result.** The [weight-1024 proof](fullvariation.md) and the [last weight-1088 exclusions](rank8complete.md) complete the proposed rank-eight exclusion. The counts below describe the earlier stage.

The remaining parity types are [listed by rank and weight](allranks.md). The [rank-eight guide](guide8.md) defines the matrices, free variables and projections used below. Here d is the dimension of the image of the common linear part of the two matrices.

| Parity weight | Matrix variation | New conclusion |
|---|---|---|
|1024|Both uv coefficients zero, d=1|[233 projected rows](bal_line.md) reduce to [223 with dependent residual free polars](bal_line_end.md).|
|1024|Both zero, d=2|[Excluded](balplane.md).|
|1024|Both varying, d=2|[313 reduce to 150](uvrefine.md).|
|1024|Both varying, d=3|[7049 ordered assignments reduce to 228 in 54 symmetry classes](bal3.md).|
|1088|d=3|[Twenty of 21 profiles excluded](full1088.md), then the [determinant contradiction](full1088_end.md) excludes the last. Only d=1,2 remain.|

These counts refer to different projections of necessary data. They do not count Boolean functions or imply realizability. Three degree-eleven combinations remain after the subsequent rank-eight exclusions. The [rank-ten calculation](ten.md) now excludes w=464,520,528. The first open value is w=532.

## Remaining priorities

1. At rank ten, use the [normal form at w=532](boundary532.md) and the two slice identities. At w=536 separate the constant radical restriction from nonconstant restrictions.
2. In degree nine, revisit the two cubic types at minimum even-residue weight using simultaneous transverse restrictions. In degree ten, begin with the remaining weight-3072 phases.

## Reproduction

From the extracted project directory run **bash degree11/verify_frontier.sh** and compare the [log](frontier_checks.txt). The new tests use Bash, Python 3.10 or newer and g++ with C++17 support. Keep assertions enabled. The [rank-eight guide](guide8.md) and [project instructions](../README.md) list earlier checks. The scripts test the finite steps. The mathematical reductions and coverage arguments are documented separately.
