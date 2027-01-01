# Biased weight 572 at m=512 and small d

Use [the biased notation](b572.md). We prove impossibility when d≤32 and W′≤37, and more generally whenever d≤32 and

    H=λ e₁P+Lα,     λ in {0,1},     α affine on y.

In these forms W′ is at least 7 or 23 respectively even without a prior cost cap.

## Normalization and the two polar pairs

Normalize R by a translation of X on y with the accompanying modulation. Since Q has nonsingular polar on y and R+Q is affine, this gives

    R=Q+τ(e),     M=v·y+ε(e),     q=R+M.

Here τ has even weight, ε has odd weight by the polar of M, and v is nonzero since m=512. This change preserves H since Z and its reference Z* acquire the same sign. It preserves the quadratic residue condition for F₀ after adjusting the label term in K as in [the setup](b572.md). We have D+H quadratic or lower since ℓ+q+q₀=R+L+q₀ depends only on e.

Each label at M=0 is a seven-flat of direction ker v. The four D restrictions are quadratic or lower, with polars equal in pairs according to e₁. The difference between the two polars is λ pol P restricted to that direction. If one polar is nonzero the two corresponding words each weigh at least 32. Any nonzero affine restriction weighs at least 64. Therefore d=0, and when λ=1 the polar of P vanishes on ker v. This forces v to be one of the three nonzero masks 1,2,3 on the first two coordinates. For λ=0 we keep all v.

## Counting the possible signs

We have C=wt(K on R=0)=k+h, and F₀=K+L on q=1,M=0. Write

    K[e]=A+(1+λ)e₁P+g+βₑ,

where g is a common homogeneous quadratic on y. Allow all four affine terms βₑ independently. Their sum has the slope of α since the quadratic correction on the ten bits contributes a slope affine in e and L is supported on a single label.

Try all eight τ and all 15808 polar representatives as in the [label case](b572labels.md). For each label sort the 512 choices of βₑ by weight on R=0. Discard tuples if 224C exceeds the right side of (1) less the minimum charge for W′, initially using n=528 and u=480+16 wt τ. This is valid since Δ≥0 by Parseval and the inequality b²≥64(|b|−16)₊. For each retained tuple try the indicated v and all eight ε. Check (1) with d=0, the true n and Δ and the minimum charge for W′.

To compute Δ, let Yᵢ be the transform on y of (Q+τᵢ)(−1)^K[i]. For a frequency r modulo the span of v the four restricted sums on the seven-flats are

    bᵢ=(Yᵢ(r)+(−1)^εᵢ Yᵢ(r+v))/2.

The four points (e,ε(e)) are affinely independent by odd weight. Thus the eight extensions of the frequency yield all magnitudes |b₀±b₁±b₂±b₃|, absorbing the label sign from L and any label constants. This evaluates all 1024 entries required for Δ.

With τ encoded by its four low-bit-first values, the following records survive the Δ check. The allowance is the largest unused amount in (1) after Δ and the stated minimum W′ cost.

| λ | τ | Records | Largest allowance over this λ |
|---:|---|---:|---:|
|0|0|4080|2880|
|0|3,12|140 each|2880|
|1|0|48|5376|

All other rows give zero. In particular the charge leaves W′≤22 or W′≤51 respectively.

## Simultaneous masks

The [integer checker](check_b572dual.py) verifies that the four β slopes sum to zero for every record. Thus α is constant. Try both bits, using the [simultaneous mask inequality](b572labels.md) with

    g_test=4χ q(1−M)(−1)^(K+L),    C=wt(K on R=0).

Restrict the pointwise choices of χZ₀,χZ₁ by the additional condition

    χ(Z₀−Z₁) ≡ 4L+8H mod 16,

which follows from the definition of V. For each choice of α take the strongest of the final three masks at scale 8. The least scaled excess over all records and both bits is 5888. This excludes every record.

Run with assertions enabled, NumPy 2 and a GNU C++17 compiler in the degree11 folder.

    g++ -O3 -std=c++17 -march=native check_b572switch.cpp -o /tmp/b572switch
    /tmp/b572switch | python3 check_b572dual.py
