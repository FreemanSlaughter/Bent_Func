# A nonzero correction on M=0

Use the [switching notation](switch532.md) at w=532, with n either 496 or 528. Here M contains a nonzero y slope v, H=0, and d=wt(D on M=0)>0. We prove impossibility. The [checker](check_dswitch.cpp) uses the graph routines in [the earlier enumeration](check_cells532.cpp).

## The restrictions of D

Both D and K+A are quadratic or lower. Write j=wt(DK on M=R=0). With the notation of the switching proof the necessary inequality before the extra spectral costs is

    224c+192d+32I−256j ≤ B(n,t) ≤ 29632−3072h,
    t=480+32h,    h=0,1,2.

In particular c,d≤floor(B/192), since j≤min(c,d) and j≤I. On each label e, M=0 cuts out a seven-flat normal to v. D there has a common polar in seven coordinates. For zero polar, positive section weights are 64 and 128. For rank at least four all sections cost at least 48. For rank two every section costs at least 32 and is a multiple of 32. Thus d=64 or 128.

If d=64 then D on M=0 is a single six-flat in one cell. Write it as E(e)f(y), with E the indicator of that label and f affine with slope independent of v. On M=1 the same expression gives D up to an affine word. Indeed (M+E)f is quadratic, since M and E have the same polar. Any remaining quadratic vanishing on M=0 equals M times an affine word. To see this, take a y coordinate b with M=b+L+β(e). Write the quadratic as b times an affine coefficient plus a term independent of b, then substitute b=L+β. This proves the assertion. Independent character shifts of the two spectral tests allow us to use Ef in both tests.

For d=128 the support on M=0 consists either of one whole seven-flat, two six-flats in different cells, or four parallel five-flats with common direction in the y space. In the last case all four restrictions have rank two and minimum weight. Their common polar determines the direction. A six-flat contains at most 40 zeros of R, since the nonsingular eight-dimensional polar restricts with rank at least four. Similarly the seven-flat and five-flat bounds are 72 and 24. This gives I≤40 at d=64 and I≤96 at d=128.

## The 1712 tuples

We need only permutations of the eight y coordinates and the four labels. Put R=Q+α with α equal to zero, the high label bit, or one according to h. Permuting labels changes L by an affine word, which can be absorbed in the test signs. The common polar of K+A in y is enumerated by the 12346 unlabeled graphs. For each of four cells, we try all 512 affine corrections in y. Their slopes must sum to zero as the total degree of K+A is at most two. Corrections can be sorted inside each α level. Keeping c at most 154,138,122 respectively gives 1712 tuples.

For each remaining tuple the checker tries all nonzero v and all eight affine adjustments of L in M. It sorts v inside groups of interchangeable coordinates identified by transpositions fixing all four K sections. It discards tuples as soon as the inequality fails, using j≤I as well as j≤wt(K on M=R=0). For d=128 the latter test suffices unless c=40. In that case h=0 and in each cell K=A or K=A+Q, the same choice in all four. The ten points of K on R=0 have y weight 0,7 or 8. They affinely span and their only dependence is their full sum, by considering the zero, all-ones and eight weight-seven vectors. Hence a six-flat contains at most seven, and the one- or two-cell alternatives have j≤14. This suffices. For four parallel flats enumerate the two further independent normals modulo v by ordering the least representatives of the three nonzero elements of their span in the quotient. Maximize 8j−I over the four cosets in each cell separately. All 341376 direction tests give a contradiction.

## Independent weighted tests for d=64

For d=64 the checker tries every possible label and affine f. At c=40 it sorts the slope of f within the two groups defined by the bits of v. It takes one label per value of M's offset, using invariance of K and R under all label permutations and the affine change of L.

On the even test set q=1,M=0 put S=(−1)^F₀. The active defect at a pair is at least 224D and also at least 192D+4(36−S(X₀+X₁)), since the active parity difference is D. Take a convex combination using coefficient u in [0,1] for the latter bound. After the basic 192D and the 80 per active even index already charged, Fourier inversion with the reserved frequency cost gives the extra lower bound

    4 [ 16p − Σ (1−u)(36−8D) − Σ (|hat(uS)|−16)₊ ].

The point sum is over the even test set and the transform uses extension by zero. On the odd test set use the weighted bound of the switching proof. Its cost is independent of the preceding choice, so any two valid lower bounds can be added.

For clarity the routine dual takes a signed test vector Y and a positive local coefficient g=36−8D or 36−8K. With cap 1500, start with w=cap·Y. Form the sign of the transform of w, setting it to zero at absolute values at most cap times the threshold (16 or 0). Transform this sign back to obtain a. Replace the unsigned magnitude of w by the value of |w|+g−Ya clipped to [0,cap], keeping the prescribed sign and support. At each step test the current mask and the average of all masks so far. These are feasible by construction. All comparisons use integers, retaining zero or positive rounded-down bounds only. The procedure needs no claim of optimality.

Of 9344 comparisons reaching the full even test, 4480 require an odd mask and 344 also use a refined even mask. All fail the necessary inequality.
