# General bounds on the biased rank-ten weights

Use the [two channels](aff528.md) with T of index weight n=496 or 528. Allow any w. Write

    F=A+zL,   J=B+zM,   U=T+L.

Here A,B have fourth part C=Γ(Q), with Q the polar of T. The quadratic or lower words L,M have a common polar P. Put ℓ=wt L, u=wt U and 2b=rank(Q+P). On the ten index bits p=(n−ℓ+u)/2 active positions have L=0, and v=(ℓ+u−n)/2 inactive positions have L=1. Use the same channel estimates with allowance 136n+63488−256−112w. The basic cost 112v+80p is now 16ℓ+96u−16n.

Write X₁−X₀=4L+8D mod 16. The fourth part of D is Γ(P) by the integer lift, since terms of order at least five in X vanish modulo sixteen. Put K=A+L+D. At every index with T=L an occurrence of K costs at least 192 in addition to the basic cost. Indeed at T=L=0, either A=1 costs 224 or A=0 and D=1 forces an X parity error at an F zero. At T=L=1 the active parity difference is K and costs 224. The degree-six part of (1+U)K is

    (Q+P)(C+Γ(P)) = (Q+P)(Γ(Q+P)+QP) = Γ₃(Q+P),

where Γ₃ is divided cube. Thus by [the section bounds](allranks.md) its weight is at least τ_b, with values 0,0,0,16,40,66 for b=0 through 5. We conclude

    112w + 16ℓ + 96u + 192τ_b ≤ 152n + 63232.

## Vanishing polar P

When L is nonconstant affine, D is cubic or lower. If D vanishes on L=0, every counted K one on U=0 costs at least 224. Otherwise at least 64 points of L=0 have D=1. Each costs at least 192 by the inactive and active parity inequalities, and on T=L=1 at least twenty K ones cost 224 each by the [hyperplane bound](aff528.md). Thus the charge 192·66 can be replaced by the smaller of 224·66 and 192·64+224·20. This gives w≤648 after rounding to multiples of four.

When L=1 the cost above 112v strengthens to 224·66 as every U zero is active, giving w≤576. When L=0, h≥132 from two copies of the ten-bit bound. The reserved frequency cost is at least Σ R²/4 by Parseval on the even channel. Each active pair then contributes at least 81 from R²/4 and its active losses. If both magnitudes are eighteen their signs agree by the equal residues modulo eight, and otherwise the losses alone are at least 128. Thus

    112(w+132)+81n ≤136n+63232,

which gives w≤688 after rounding to multiples of four.

These bounds force M=0. Indeed a nonconstant affine M has 512 ones, and B on its zero hyperplane has weight at least 92 by two parallel eight-bit sections of rank eight. Hence w≥512+2·92=696. Constant one gives w=1024, also impossible. In particular w is twice a ten-bit quartic weight and therefore divisible by eight.
