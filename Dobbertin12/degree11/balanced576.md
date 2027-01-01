# Balanced parity for the varying model at weight 576

Use the [unique varying model](vary576.md). We exclude t=1024 in the [rank-ten normalization](allranks.md). This uses the same inequalities as [the rank-two proof at 560](j2balanced.md), with a different label and different multiplicities throughout.

Set e=(x₁,1+x₂+x₃+x₄+x₅+x₆+x₇), L=e₁e₂, S={L=1}, Q′=Q+pol L. Since Q′ is nonsingular, translate as at 560 to have F(x,z)=F₀(x)+zL. Take T=q+z, D=F₀+qL. Its fourth part is Γ(Q′). On each label Q and Q′ both restrict with rank six by orthogonality of the two normals for the inverse polar. Thus all four section bounds at 560 apply.

## Digits and integer bounds

Keep the notation a,i,u,v,c,l,G from the 560 proof. Use the same binary digits

    P=(v−2+4L)/8,   H=(Z₀+Z₁−4L)/8,   H₀=(l−4L)/8,
    N=(v−2+4L)/16,   N′=(Z₀+Z₁−4L−8H)/16.

Each later division is used only after the preceding digits are fixed. Although L involves more coordinates here, its two defining affine bits can be taken as coordinates. The integer divisibility arguments are unchanged.

The [checker](check_balanced576.py) verifies [integer certificates](balanced576.json) using the two energy equalities, the local channel inequalities, the required zero, section weights 32 through 224, whole weights 232 through 792 on D and D+P, the label characters on v, and the counts of (e,B,G) as at 560. It gives wt P≤108 and then wt N≤59. Since the respective degrees are at most three and four, both vanish. The error E=(a−2(−1)^(D+L))/8 modulo two has weight at least twelve by [sparse reconstruction](bal560.md).

With this bound the checker gives wt H outside S at most 119. Thus H=εL for a bit ε. Indeed H is quadratic or lower and a nonzero common quadratic part outside S costs at least 3·64, while a nonzero affine section costs at least 128. Now N′ has degree at most three by the sum divisibility as at 560, with at most 47 ones outside S. A nonzero common cubic part costs 3·32 there and a nonzero quadratic section at least 64. Thus N′ vanishes off S. It follows that B₁=B+H₀=B+L(q+ε) has fourth part Γ(Q′) and

    C₁=((−1)^L c−2+8B₁)/16 mod 2

also weighs at least twelve by the same reconstruction. Impose |Σ Gl|≤6144 and |Σ L(−1)^H₀ f|≤1024 for f=c,l as in the earlier proof.

## Final cases

Group the 2048 affine corrections of q₀=⌈wt x/2⌉−1 modulo two, absorbing ε, by the three counts of H₀ ones at G=1,−3,5. Of fifteen triples, twelve give Σ(u²+c²)<1024² after dropping the corresponding lower bound. The others give

| Triple | wt E at most | wt D |
|---|---:|---:|
|78,49,1|15|268–482|
|80,48,0|14|296–482|
|64,64,0|24|234–542|

The first two rows fail [reconstruction through fourteen](bal560.md). In the last row wt B₁=232, since G≡1+4B mod 8. Thus B₁ has the minimum symmetric model in suitable coordinates. As D+B₁ is quadratic or lower, write U=D+B₁. Then E agrees modulo quartics with E_ref+B₁U from [the moment comparison at 560](j2balanced.md). The [same enumeration](check_j2moments.cpp) through weight 28 has only four possibilities. The two of rank 28 exceed 24 and the other two have wt D=232 or 792, contradicting the last interval.

Run **python3 check_balanced576.py** in the degree-eleven directory with NumPy 2 and assertions enabled. The earlier reconstruction and moment checks are in [the 560 script](verify_progress560.sh).
