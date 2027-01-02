# A stronger rank bound at the p=0 endpoint

In the [remaining p=0 branch at w=960](upper960.md), in fact **c=76 and d₀=422**.

Use the notation in the [pair against triple bound](../spectral/odd.md). The rank there is at least **26**. Indeed if s≥8, t≥s+1 and t=9,s=8 is impossible since 11−t≤dim C(P)≤t−s in that case. This gives t+2s≥26. It remains to rule out s=7.

In dimension seven a radical-free three-form Q has dim C(Q)=1. Work over the algebraic closure as in that bound. If the dimension exceeds one, take a nonscalar endomorphism A satisfying

    Q(Ax,y,z)=Q(x,Ay,z)=Q(x,y,Az).

These relations follow from alternation of the associated form. Subtract an eigenvalue times the identity, leaving a nonzero singular map. The rank of this map is the support dimension of its associated nonzero three-form, hence at least three. Generalized eigenspaces are mutually orthogonal in any two slots by moving the corresponding polynomial projectors between slots. Multiple eigenvalues would therefore split Q into radical-free summands, necessarily on three and four variables. But a nonzero three-form on four variables is simple, with a radical.

Thus A is nilpotent. Take its last nonzero power N, still with the same relations and with alternating associated form (in characteristic two, move even powers equally into two equal slots, and for odd powers use alternation of the form associated to A). Now N²=0, forcing rank exactly three. Put U=im N, K=ker N. We have Q(U,K,−)=0. Contractions by U therefore give the entire three-dimensional space of two-forms on the quotient by K. But for v in K outside U, its contraction also descends to that quotient, by alternation and K=U+⟨v⟩. This violates injectivity.

Hence s=7 would give t−s≤1 and consequently 11−t≤t−s≤1, impossible. The stronger rank makes c≥2(12+26)=76. The bound d₀≤480−3c/4 now gives d₀≤423, proving the assertion by evenness.
