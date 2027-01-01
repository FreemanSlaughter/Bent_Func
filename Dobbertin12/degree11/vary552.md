# Weight 552 forces a fixed radical

Write J(x,z)=B(x)+zL(x) in the [rank-ten normalization](allranks.md). The fourth part of B is the divided square of a nonsingular polar on ten bits, L has degree at most two, and z is the polar radical. We show

    wt J=552    implies    L=0.

This covers all parity weights and uses just the quartic model. It reduces the problem to ten-bit words B of weight 276.

## A transverse minimum

Suppose L is nonzero. The [affine case](r10pairs.md) excludes polar rank zero. At ranks d=2,4,6,8,10 the [product floors](vary544.md) on wt(B(1+L)) are 32,42,42,40,50, respectively. Since

    552 = wt L + 2 wt(B(1+L)),

the only possibilities for (d,m), m=wt L, are (2,256), (4,384) and (6,448). Choose B of minimum weight b among sections z=affine(x). The unnormalized transform D of L times the sign of B satisfies

    |D(a)| ≤ D(0)=552−2b,     mean D²=m.

Indeed the difference of the weights of a pair of parallel transverse sections is ±D(a). Thus b≤268, with 268 possible only for d=2. The [ten-bit weight classification](quartic10.md) leaves 232,260,264,268, each with [one model through 264](form10.md) and [one at 268](b536.md).

For d=2, L indicates an affine eight-flat. The [checker](check_vary552.py) takes each model and all 697004 flats. With U the transform of the sign of B and independent normals i,j, four times D(0) equals

    U(0)+a U(i)+c U(j)+ac U(i+j),    a,c in {1,−1}.

It suffices to take i<j<i+j in binary encoding, using binary vector addition. No value matches.

## A required signed sum

Let F be the unnormalized transform of the indicator B. As in the [rank comparison at 544](vary544.md), the normalized transform of the sign of L is supported on a linear d-space R. There it equals 2^(−d/2) S for a quadratic sign S with S(0)=1. Hence

    Σ_{x in R, x≠0} F(x) S(x) = 2^(d/2)(552−b−m)−b.

The table gives the magnitude required. The sum must be negative in every entry.

| b | d=4 | d=6 |
|---:|---:|---:|
|232|488|1256|
|260|628|1508|
|264|648|1544|

Put A=Σ over nonzero x in R of |F(x)|. If S agrees with the sign of F at a nonzero term this uses 2|F(x)| of the difference between A and the required magnitude.

For b=232, the [clique comparison](model548.md) gives at most seven or sixteen large entries below the maximum clique, at d=4 or 6 respectively. Large entries have magnitude 48 and the rest at most eight, so this would give at most 400 or 1144. Thus a full clique occurs. By symmetry take the first d coordinates. Here A is 520 or 1288, leaving 32 in each case. At all weights one and two the magnitude is 48, so S is forced there. Together with the origin this fixes the quadratic sign, the sign of σ₂ on R. The checker verifies that it opposes F everywhere F is nonzero away from the origin, giving the wrong magnitude in both cases.

## Projecting the spectrum

For the remaining models use the first k dual coordinates, k=6 at b=260 and k=4 at b=264. Let X be the projection of R onto this block, with dimension a, and Y its kernel in the last 10−k coordinates. The checker tries every X,Y using the subspace generator at 544. For each nonzero x in X, choose the coset of Y at x maximizing the sum of |F|, independently for each x. At zero use Y itself and omit the origin. This upper bound on A has the following maxima.

| b | d | a in order | Bounds in order |
|---:|---:|---|---|
|260|4|0 through 4|636, 596, 580, 476, 500|
|260|6|2 through 6|1636, 1412, 1372, 1292, 1596|
|264|4|0 through 4|680, 600, 584, 520, 680|
|264|6|0 through 4|1640, 1432, 1384, 1432, 1640|

## Weight 260

At d=4 only a=0 qualifies. At d=6 only a=2 or 6 qualifies. In the first two configurations R contains all of the final four-dimensional block, a sum of two planes. The six nonzero axial points have F=76, so S must be negative on all six even for the larger allowance 1636−1508=128. At a sum of two nonzero points on opposite axes the sign is therefore given by a bilinear pairing. For each of the three choices on the first axis, at least one of the three partners gives positive sign. Here F=20, so the loss is at least 120. This already excludes d=4, leaving only eight units at d=6,a=2. For all 21 qualifying X at a=2 the checker finds a vector x of weight one or six. At (x,0), F=28, and at (x,y) with y on either axis F=36. These signs would all have to be negative as well. The polar pairing between x and the three nonzero elements of one plane would be one at all three, impossible by linearity.

At d=6,a=6 the last four coordinates are a linear map of the first six. Each vector of weight two or five with nonzero image loses at least 32 from the projection bound, since |F| there is 44 for zero image and at most 12 otherwise. A nonzero scalar component hits at least six such vectors by counting pairs and complements of units. This exceeds the allowance 1596−1508=88. Thus the map vanishes. The actual A is 1540, and weights one and two again force S, now the sign of σ₁+σ₂. This gives the full magnitude 1540, a contradiction.

## Weight 264

The model has two interchangeable four-bit blocks followed by a two-bit block. At a=0 the checker finds only the second four-bit block for d=4, or the entire last six bits for d=6. At a=4,d=4 a nonzero image in the other six bits of even one vector of weight two or three loses at least 40 from 680. These vectors span, so the map is zero. At a=4,d=6 the only qualifying Y is the last two-bit block. A nonzero image modulo Y loses at least 48 per vector, occurring at least eight times if the linear map is nonzero. The allowance is only 96. Thus R always consists of one four-bit block and, at d=6, the final two bits.

At d=4 the fifteen magnitudes are 40 and 48. There is no way to lose exactly 32. At d=6 the three nonzero axial points of the last plane have F=80, forcing negative signs. For each of the five first-block vectors x of weight one or four we have F(x,0)=−40 and F(x,y)=−32 at each nonzero y of the plane. All four signs cannot be positive, since this would require the polar pairing of x with all three nonzero plane vectors to be one. Hence the loss is at least 5·64, again impossible.

This finishes the exclusion. Run the checker with Python and NumPy alongside the earlier degree-eleven checkers.
