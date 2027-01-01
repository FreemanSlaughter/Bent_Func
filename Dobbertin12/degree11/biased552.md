# Biased parity at weight 552 with a fixed radical

For t=992 or 1056 use the [classification at 276](form276.md) on ten core bits x and the radical bit z. We have T=T(x), J=B(x), F=A(x)+zL(x), A+B quadratic or lower, L affine. Here L is the difference of F. Put n=wt T on the core. After charging J and the required zero of X the [channel allowance](aff528.md) is

    b(n)=136n+63488−112·552−256,    b(496)=68864,    b(528)=73216.

All transforms below are unnormalized on ten bits.

## Constant difference

The [constant-one argument](genone.md) excludes L=1. For L=0 put h=wt(A on T=0) and W equal to the transform of T(−1)^A. By the [uniform congruence](genzero.md) each W entry is four modulo eight. Thus the [discrete estimate](tenzero.md) requires

    80n+224h+1024 ≤ 144n+224h−4 Σ (|W|−16)₊ ≤ b(n).

The [checker](check_biased552.cpp) enumerates all quadratic or lower additions to B through the implied limit on h. Each minimum in the last column exceeds the corresponding allowance.

| Model | n | Limit | Corrections | Least middle expression |
|---:|---:|---:|---:|---:|
|1|496|125|46|75024|
|1|528|133|1342|80848|
|2|496|125|8|73744|
|2|528|133|5350|75904|

## Nonconstant difference

Put T′=T+L, n′=wt T′ and p=(n+n′−512)/2. This is the size of the set T=1, L=0. Write

    X₁−X₀ ≡ 4L+8D,     Z₁−Z₀ ≡ 8D′    modulo sixteen.

Here D,D′ have degree at most three and D+D′ has degree at most two. Use the counts

    k = wt(A on T=L=0),       e = wt(A+1+D on T=L=1),
    a = wt(D′ on B=0),        d = wt(D on L=0),
    I = wt(D on T=L=0),       i = wt(D on T=L=0, A=1).

Let U=T(1−L)(−1)^A and let H be its transform. By the [two-channel estimate](tenaff.md) with the current value of w,

    Δ = 64p−4 Σ (|H|−16)₊ ≥ 0,
    224(k+e)+192(a+d−i)+Δ ≤ R = b(n)−112(512+p−n)−80p.

| n | n′ | p | R |
|---:|---:|---:|---:|
|496|496|240|20992|
|496|528|256|17920|
|528|496|256|25856|
|528|528|272|22784|

Set B′=B+D′ and K=A+L+D. Then K+B′ is quadratic or lower. The [level and hyperplane estimates](aff528.md) imply k,e≥20 and

    wt(K on T′=0) = k+e+I−2i ≥ 66.

We first show **d=0**. If d>0 and D′=0 then d≥128 by the quadratic minimum on nine bits. Even 192d+224e≥29056 is impossible. If D′ is nonzero then

    2a = wt D′+wt B′−276 ≥ 128+232−276 = 84

by the cubic minimum and the [quartic classification](quartic10.md). For d>0 the [low-weight gap](../spectral/zero.md) gives d≥96 or d=64. The former is excluded by 192(a+d)+224e. In the latter case the support on L=0 is an affine six-flat. The nonsingular polar on ten bits restricts with rank at least two on that flat, so I≤48. Consequently

    224(k+e)+192(d−i)
      = 128(k+e)+192d+96(k+e−2i)
      ≥ 128·40+192·64+96(66−48) = 19136.

Adding 192a≥8064 exceeds every R.

## A single ten-bit comparison

We now have h=wt(K on T′=0)=k+e, and A=K on L=0. The test is

    224h+192a+Δ ≤ R.

If D′ is nonzero then h≥66 forces a≤57, hence wt B′≤262 by the formula for 2a. This leaves just the [models at 232 and 260](form10.md) with a≥42 and 56, respectively. If D′=0 use the original model with a=0.

Work in the model coordinates for B′. By translation we may take T′ to be the model quadratic q or q+1. The translation changes B′ by q times a linear word plus a quadratic or lower word, by contracting the divided square of its polar. Replacing q by T′ in this correction changes it by at most a linear term. Absorb the quadratic or lower part into K+B′. The remaining T′ times a linear word vanishes on T′=0 and only modulates the transform on T′=1 by a frequency shift. This preserves h and Δ. The same argument applies to T and A in the constant case.

Enumerate K=B′ plus a quadratic or lower word by the [six plus four scan](aff528.md), with the cap obtained using the maximum R at the given n′. For each L(x)=b·x+c with b nonzero put s=(−1)^c. If W is the transform of T′(−1)^K and Y that of T′, then

    H(j)=(W(j)+s W(j+b))/2,   p=(n′+s Y(b))/2,   n=512−n′+2p.

The table counts all choices of L across the listed corrections that meet the inequality before charging Δ. The last column is the smallest excess over R after charging Δ and using the indicated lower bound on a.

| B′ | n′ | Limit | Corrections | Hyperplane tests | Least excess |
|---|---:|---:|---:|---:|---:|
|1|496|115|16|16368|768|
|1|528|101|0|0|—|
|2|496|115|6|6138|736|
|2|528|101|2|2046|2240|
|232|496|79|2|2046|3712|
|232|528|65|0|0|—|
|260|496|67|0|0|—|
|260|528|53|0|0|—|

Every excess is positive. Thus the even channel already suffices once the parity costs are included.
