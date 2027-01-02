# Inactive bounds for five full-dimensional boundary models

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Combine the [six-bit fibre calculation](h80_ff704.md) with the [positive cost on minimum nine-flats](ff704.md). The bounds in the table hold without fixing the odd phase. The last column uses D even and D≥309+3b/4.

| Model | Number of minimum nine-flats used | b at least | D at least |
|---|---:|---:|---:|
| b102 | 5 | 48 | 346 |
| b177 | 3 | 64 | 358 |
| b181 | 3 | 52 | 348 |
| b265 | 4 | 48 | 346 |
| b312 | 2 | 52 | 348 |

## Label tests

Take each model from the [boundary list](boundary704_models.txt). Write x for the coordinates 0,1,3,9,10, numbering from zero. Write y for the six remaining coordinates in order. Thus the mask of y is 500. Each T is affine on the fibres of x, say g(x)+F(x)·y. The [checker](boundary_ff704.cpp) verifies the split. Ten fibres are entirely inactive and the others have one inactive hyperplane each. As in h80 at most ten nonzero labels have F(x) in any four-space. A nonzero pure y quartic part in B would therefore cost at least 64.

Write b₀ for the claimed lower bound on b. Suppose b<b₀. Try cubic then quadratic leading parts in y, using the same equations as in [h80](h80_ff704.md) with 120 or 240 unknowns. An affine offset g(x) has no effect on the restriction of the leading part. In degree d=3,2 set u=2^(5−d). Write J for the labels where the leading part on the inactive fibre is nonzero. Define the cost of a set of labels to be its cardinality plus the number in it with F(x)=0. Thus u times the cost of J is at most b. The integer budget for this cost is floor((b₀−1)/u).

List every affine three-flat H in the x space that gives weight 64 on its preimage. Each contributes at least 16 to b by the minimum nine-flat result. Therefore 16 plus u times the cost of J outside H must be less than b₀. The checker uses these inequalities as labels are added to J. For all models except b177 no cases remain.

## The additional tests for b177

On labels outside J the inactive restrictions have degree at most d−1. Any nonzero word there costs at least two units, or four on a full fibre, by minimum distance. If fewer than four units remain, all the listed three-flats must meet J or the union of J with a single additional half-size label. If fewer than two units remain no additional label is possible. This removes 48 of the 240 quadratic cases. In the other 192, the linear equations imposed on labels outside J already force a label in J to have vanishing leading part on the inactive fibre, a contradiction. This implication is checked by reducing all the equations of that label against the current echelon basis.

The 48 cubic cases have fewer than two units left. Require B to vanish on every inactive point outside J. By [integer expansion](b21_672.md) B=R(T)+G, where R(T) is bit one of the integer sum of the ANF terms of T and G is an arbitrary polynomial of degree at most four in eleven variables. Even allowing all 562 coefficients of G, each binary system is inconsistent. This proves the table.

Run `bash verify_boundary_ff704.sh` with GNU C++17 to reproduce the [transcript](boundary_ff704_checks.txt). Its leaf counts are taken before the additional tests.

## Four residues of higher weight with the same cubic part

The following bounds use the cubic part of b177 alone. Replace **all** lower terms in b177 by the quadratic and linear terms indicated below, with zero constant. The quadratic mask indexes the 55 two-bit monomial masks in increasing numerical order, starting at bit zero. The linear mask uses the eleven original coordinates.

| Residue weight | Quadratic mask | Linear mask | Full inactive fibres | Empty inactive fibres | Maximum hits | b at least | D at least |
|---:|---:|---:|---:|---:|---:|---:|---:|
|736|13194141640704|0|9|0|11|48|360|
|736|2097152|0|9|0|11|48|360|
|768|137438953488|2|9|1|10|32|362|
|768|2106370|0|8|0|12|32|362|

Here hits count the labels with F(x) nonzero in a common four-space. With p full inactive fibres, q proper inactive hyperplanes and maximum hits h, a nonzero pure y quartic costs at least 4p+2(q−h), at least 56 throughout the table. In the cubic and quadratic tests skip a label with F(x)=0 and g(x)=1, since it contributes no inactive points or equations. Count 64 active points there when forming the nine-flats. Both weight-736 cases have two minimum nine-flats from the label test. Neither weight-768 case needs any such flat. The same [verifier](verify_boundary_ff704.sh) leaves no solutions in any of the eight tests, even before the additional tests for b177 at weight 704. The last column uses D even and D≥1+7w/16+3b/4.
