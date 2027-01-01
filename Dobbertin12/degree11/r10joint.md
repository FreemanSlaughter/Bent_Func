# A joint cell bound at t=1056

In the [sum and difference calculation](r10pairs.md), take t=1056. Then **(i,j)=(5,4) is impossible**, and **(i,j)=(4,5) requires wt L=480 and w≤628**. These restrictions hold at every auxiliary weight.

Use x,y,f,g,m,u there on each side, and put v=f+u and s=q+m over the binary field. The fourth parts of f,u,v are respectively

    F₄=Γ(Q),   U₄=Γ(P),   V₄=F₄+U₄.

For any of these words with fourth part H, its weight on either level of m is bounded below by the Gram estimate of the preceding calculation for HP. Likewise for either level of s use H(Q+P). For each of the four joint levels of q and m use **HQP**, of degree eight if nonzero. Indeed multiplication by the two level indicators gives precisely this eighth part. The zero form gives the trivial bound. Retain all these estimates for each individual simultaneous normal form before taking maxima.

The remaining formulas use ordinary integers. Write

    K = −7(x+y)²−8(x−y)².

On the X side the following expression is nonnegative at every point.

    K + 8192 + 2432q − 256m − 1552s − 4096 [q=x=0] − G

For i=5 take

    G = 3072u(1−m) + 64v(1−s) + 512f(1−q)(1−m) + 3584vqm.

For i=4 take

    G = 3136v(1−s) + 1024f(1−q)(1−m) + 3072uq(1−m) + 512vqm.

On the Z side the following expression is nonnegative.

    K + 8160 + 32(1−2q)(x+y) − (x+y)²
      − 1792m − (2048f+1536u+1536v)(1−m)

The [integer checker](check_r10joint.py) verifies these inequalities by direct substitution over the allowed states. Sum them on both sides. By the two Parseval equalities, the combined K sum is −15·1024². On Z the sum of 32(1−2q)(x+y)−(x+y)² is nonpositive by the occupied frequency estimate with q of rank ten. Use wt q=528, at least one zero with q=x=0 on X, and the quadratic weight floors for m,s on X.

Let l be wt L and n the number of ones of f on m=0 on the Z side. The sum thus gives an upper bound on

    1792l+2048n

by inserting the Gram estimates on all other negative terms. Here w=l+2n. Subtract both the quadratic floor for l and the Gram floor for n with their respective multipliers. Taking the largest remainder over all 27 normal form records at (5,4) gives −6144, a contradiction.

At (4,5) subtract only the multiplied floor for n to obtain 1792l≤893056. Hence l<512, forcing l=480 by the rank-eight weight formula. Subtracting instead 768·480 gives 1024w≤643200, hence w≤628.

Run `python3 check_r10joint.py` with [check_r10pairs.py](check_r10pairs.py) beside it. Both use only the Python standard library.
