# Degree ten, hyperbolic parity of polar rank four: first results

**The case and why it was chosen.** Among the sixteen open cases of [allranks10.md](allranks10.md), the hyperbolic parity of polar rank four, Q=a_1b_1+a_2b_2 of weight 1536, is the most constrained. The support of Q is small (six of the sixteen cosets of the radical), so the budget is small. The quadric {Q=0} is large, and the first digit on it determines the first digit everywhere up to gauge (Proposition 1), so every first-digit question is a question about T₀. Among the open hyperbolic cases it has the largest cosets of the radical, and it is the only one in which single-coset Fourier bounds act on nonaffine phases ([A, Section 5]).

**Results.** Notation is that of [allranks10.md](allranks10.md), which is cited as [A]. Let f be balanced of degree ten on twelve bits with |W| ≤ 72, and suppose the parity of Y=W/8 is hyperbolic of polar rank four.

* **Theorem A.** T₀ is not zero. Hence 128 ≤ t₀ ≤ 930 and t₀ ≡ 0 mod 4.
* **Theorem B.** It is impossible that D_1 has degree at most two on every coset of the radical and that the polar forms of these sixteen restrictions take at most two values. This includes the case where D_1 is affine on every coset, the case of one common polar form, and the one-form pencils, where the values are 0 and one form R.

The case as a whole is **not** settled. Section 5 says exactly what remains. Theorem A uses the first digit only. Theorem B needs the second digit: the one-form pencil of rank eight passes every first-digit test of [A].

All finite facts are checked by [check_rank4.py](check_rank4.py). The numbered items of its output are cited as (P1) to (P8).

## 1. Setting and structure

Coordinates are e=(a_1,b_1,a_2,b_2) and z in F_2^8, with Q=a_1b_1+a_2b_2. Let Ev and O be the sets of e with Q(e)=0 and Q(e)=1. Then |Ev|=10 and O={1100, 1110, 1101, 0011, 1011, 0111}. The slices are the sixteen cosets {e}×F_2^8 of the radical, ten even and six odd.
By [A, Corollary 2], D_1=Γ_2+c with Γ_2=a_1b_1a_2b_2 and a cubic c. Write c=Σ_N z^N c_N(e) with deg c_N ≤ 3−|N|, and φ_e=D_1(e,·). On an even slice φ_e is the indicator of Y ≡ 2 mod 4, and t₀=Σ_{e in Ev} wt φ_e. On an odd slice r=(−1)^{φ_e}. An even slice is called T-free if φ_e=0.

Facts on F_2^4 (P1): the restriction of polynomials of degree at most 3 in e to Ev is onto with kernel Q·Aff(e). For degree at most 2 it is onto with kernel {0,Q}. For degree at most 1 it is injective, and so is the restriction to O.

**Proposition 1.** (a) A cubic in (e,z) that vanishes on {Q=0} lies in Q·Aff(e,z).
(b) T₀ determines D_1 up to the gauge of [A, Lemma 3]. The statements of this note are invariant under that gauge.
(c) If D_1 has degree at most j in z on every odd slice, or on every even slice, for j=1 or 2, then it does so on all sixteen slices.

*Proof.* (a) Each c_N vanishes on Ev. So c_∅ lies in Q·Aff(e), c_N lies in {0,Q} for |N|=1, and c_N=0 for |N| ≥ 2. (P2) confirms the dimension count in twelve variables: the 299 monomials of degree at most 3 have rank 286=299−13 on the zeros of Q.
(b) Two first digits with the same T₀ differ by a cubic vanishing on {Q=0}. The gauge consists of the additions of Q·(affine), it preserves all hypotheses, T₀, and the norms L of [A, Corollary 5].
(c) For |N| ≥ 2, c_N has degree at most 1 in e, and a polynomial of degree at most 1 vanishing on O or on Ev is zero. ∎

## 2. Theorem A

*Proof.* Suppose T₀=0. The first digit Γ_2+a_1b_1 vanishes on {Q=0}: on Ev, a_1b_1=1 forces a_2b_2=1, so e=1111, where Γ_2=1. By Proposition 1(b) we may assume D_1=Γ_2+a_1b_1. On the odd slices Γ_2=0, so g=Q(−1)^{D_1} equals a_2b_2−a_1b_1 as a real function. Its transform vanishes unless ζ=0, and at (η,0) it is 256 times

    4·[η_1=η_2=0](−1)^{η_3+η_4} − 4·[η_3=η_4=0](−1)^{η_1+η_2},

which is zero at η=0 and ±4 at six other points. So L=256·24 and S ≤ 768 by [A, Corollary 5]. Then (4.2) of [A] reads 64 ≤ 2S−1536 ≤ 0. ∎

So T₀ is a nonzero function of degree at most 5, and the range of t₀ follows from [A, Section 6] and (4.3) of [A]. (P3) recomputes t₀=0 and L=6144 for this first digit and for random gauge translates.

## 3. Joint bounds for classes of odd slices

For a subset O' of O let Λ(O') be the largest value of ‖v̂‖₁ over the sign vectors v on O', extended by zero to F_2^4. The transform is the one in four variables. By convexity the same bound holds for real v with |v_e| ≤ 1.

**Lemma 2.** Let O' be a set of odd slices whose partial transforms r̃_e(ζ)=Σ_z r(e,z)(−1)^{ζ·z} are all supported in one set K with |r̃_e| ≤ M. Then Σ_{e in O'}Σ_z rY ≤ |K|·M·Λ(O')/8.

*Proof.* [A, Lemma 4] for g=r on the slices of O' and zero elsewhere. Its transform at (η,ζ) is Σ_{e in O'}(−1)^{η·e}r̃_e(ζ), so ‖ĝ‖₁=Σ_{ζ in K}‖r̃_·(ζ)^‖₁ ≤ |K|·M·Λ(O'). ∎

(P4): Λ(O') is 16, 16, 24, 24, 30, 36 for |O'|=1,…,6, for every subset of that size. No four points of O form a flat. Over all splittings of O into two classes, Λ(O')+Λ(O∖O') ≤ 48.
Two special cases are used. For odd slices with affine φ_e of one common slope, K is a point and M=256, so the bound is 32Λ(O'). For odd slices whose φ_e are quadratics with the same polar form of rank 2h and slopes in one coset of its image, |K|=4^h and M=2^{8−h}, so the bound is 2^{5+h}Λ(O').

## 4. Theorem B

**Hypothesis (P).** Every φ_e has degree at most two, and the polar forms R_e of the φ_e take at most two values.

(P) is invariant under the gauge and under linear changes of z. The entries of R_e are the c_N(e) with |N|=2, which are affine in e. So R_e=R_0+Σe_iR_i, and under (P) there are an affine function ℓ on F_2^4, possibly constant, and forms A and R with R_e=A+ℓ(e)R. The proof treats first the two-valued families with both values nonzero, by a count, and then the families with values in {0,R}, which need the normalization below. There let 2h be the rank of R, and U the span of the first 2h coordinate directions of z.

Every even slice whose polar form has rank 2a ≥ 2 has wt φ_e ≥ 128−2^{7−a}, and every odd slice contributes at most min(2304, 512·2^a) to S ([A, Corollary 6] and the trivial bound). By (P6) the zero set of a nonconstant affine function on F_2^4 contains either six points of Ev and two of O, or four of each.

**Two nonzero values.** Let A, of rank 2a, be the value on the class with six even and two odd slices, and B, of rank 2b, the value on the class with four and four. Then the cost is at least 28(6(128−2^{7−a})+4(128−2^{7−b}))+64 and the budget at most 2(2·min(2304,512·2^a)+4·min(2304,512·2^b))−1536. For all sixteen pairs (a,b) with 1 ≤ a,b ≤ 4 the cost exceeds the budget, by at least 2368 (P7). This excludes two nonzero values. From here on the values are 0 and R, that is R_e=ℓ(e)R.

**Normalization.** After a linear change of z,

    φ_e(z) = ℓ(e)β(z) + s_e·z + κ_e,   β = z_1z_2+…+z_{2h−1}z_{2h},

where the coordinates of s are polynomials of degree at most 2 in e and κ has degree at most 3 plus the term Γ_2. Indeed the quadratic Σ_N R_N z^N becomes β plus a linear function, and the linear function times ℓ(e) is absorbed in s.
By (P1) the values of s on Ev determine s up to the addition of Q·v, and Q·v is a gauge term that shifts all odd slopes by v.

Facts about one slice with ℓ(e)=1, all checked for every slope in (P6):

* (W) wt φ_e is 128−2^{7−h} or 128+2^{7−h} if s_e lies in U, and 128 otherwise.
* (X) r̃_e has modulus 2^{8−h} on the coset s_e+U and vanishes elsewhere.
* (G) e_2(φ_e) has fourth part G_h=Σ_{j<j' ≤ h} z_{2j−1}z_{2j}z_{2j'−1}z_{2j'}, which is Γ(R) of [A, Section 7].

For ℓ(e)=0 the slice is affine: wt φ_e is 0, 256, or 128, r̃_e is ±256 at s_e, and e_2(φ_e) has degree at most 2.

**Costs and budget.** The budget is 2S−1536, and by (4.2) of [A] it must cover 28t₀+64+48(n_4+w₁). We use:

* (c1) An even slice with ℓ=1 costs at least 28(128−2^{7−h}). If its slope is not in U, or its weight is not the least one, it costs at least 28·2^{7−h} more.
* (c2) An even slice with ℓ=0 is T-free or costs at least 28·128=3584.
* (c3) Level two, by [A, Lemma 9] and (G), with D the common quartic form: a T-free even slice has at least m(D) points with |Y|=4. An odd slice with ℓ=0 has at least m(D) points with |Y| in {3,5}. An odd slice with ℓ=1 has at least m(G_h+D) such points. Each such point costs 48.
* (m) m(X) ≥ 16 for X ≠ 0, and m(G_h) ≥ 0, 16, 32, 46 for h=1, 2, 3, 4 ([A, Section 7] and section E of check_ranks10.py).
* (b1) An odd slice contributes at most 512 to S if ℓ=0 and at most min(2304, 512·2^h) if ℓ=1 ([A, Corollary 6] and the trivial bound).

*Proof of Theorem B for values in {0,R}.* Assume R_e=ℓ(e)R.

**Case ℓ=0 (all slices affine).** By (b1), S ≤ 3072 and the budget is at most 4608. By (c2) at most one even slice is not T-free. If all are T-free, T₀=0, against Theorem A. Otherwise let e_0 be the exception. Its weight is 128, since 256 would cost 7168. So s vanishes on Ev except at e_0, and s=κ_{e_0}σ+Qv, where κ_{e_0} is a quadratic equal to the point function of e_0 on Ev. Thus s takes at most two values on O. By Lemma 2 and (P4), S ≤ 32·48=1536, and the budget 1536 is less than the cost 28·128+64=3648.

**Case ℓ=1 (one common polar form), h ≥ 1.** By (c1), t₀ ≥ 10(128−2^{7−h}), which is 640, 960, 1120, 1200 for h=1,…,4. For h ≥ 2 this exceeds 930. For h=1 the cost is at least 17984 and by (b1) the budget is at most 2·6·1024−1536=10752.

**Nonconstant ℓ.** By (P6) the zero set of ℓ contains either six points of Ev and two of O (type I) or four of each (type II).

*Type II.* Six even slices and two odd slices have ℓ=1. By (c1) the cost is at least 6·28(128−2^{7−h})+64, which is 10816, 16192, 18880, 20224. By (b1) the budget is at most 2(2·min(2304,512·2^h)+4·512)−1536, which is 6656, 10752, 11776, 11776.

*Type I.* Let E_R and O_R be the four even and four odd slices with ℓ=1, and E_A and O_A the six even and two odd slices with ℓ=0. By (c1) and (b1) the cost is at least K_h=4·28(128−2^{7−h})+64 and the budget at most B_h=2(4·min(2304,512·2^h)+2·512)−1536:

| h | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| K_h | 7232 | 10816 | 12608 | 13504 |
| B_h | 8704 | 16896 | 18944 | 18944 |
| slack | 1472 | 6080 | 6336 | 5440 |

Step 1: D=0. If D ≠ 0, each of the eight slices with ℓ=0 costs at least 48·16=768 more, by (c2), (c3), and (m). That is 6144, which exceeds the slack except for h=3. For h=3 and D ≠ G_3 the four slices of O_R cost 768 each in addition, and 6144+3072 exceeds 6336. For h=3 and D=G_3, m(D) ≥ 32 and the eight slices cost 12288.

Step 2. With D=0 the slices of O_R cost 48·m(G_h) each, in total at least 0, 3072, 6144, 8832. The slack becomes 1472, 3008, 192, and a negative number for h=4. So h ≤ 3.

Step 3. The remaining slack is less than 3584, so by (c2) all six slices of E_A are T-free, and s vanishes on E_A. Then by (P6):

* (R1) the two slices of O_A have equal slopes,
* (R2) after a gauge shift, the slopes on O_R are the four sums of three of the four slopes σ_p, p in E_R.

By (R1) and Lemma 2 the two slices of O_A contribute at most 32·16=512 to S, not 1024. The slack drops by 1024, to 448, 1984, and a negative number for h=3. So h ≤ 2.

Step 4, h=1. A slice of E_R with slope outside U costs 1792 more by (c1), which exceeds 448. So all σ_p lie in U, and by (R2) the four slices of O_R have slopes in one coset of U. By Lemma 2 they contribute at most 2^6·24=1536 to S, not 4096. The slack drops by 5120.

Step 5, h=2. A slice of E_R of weight above 96 costs 896 more, so at most two of them have this property, and by (W) at least two of the σ_p lie in U. By (R2) two slices of O_R have slopes in the same coset of U. Splitting O_R into classes by coset, with at least one class of size two or more, Lemma 2 and (P4) bound the contribution of O_R by 2^7 times 16+16+16, 16+16, 24+16, or 24. The largest is 6144, not 8192. The slack drops by 4096, below zero. ∎

(P7) recomputes every number of this proof. It also evaluates the level-one slack with the class bound of Lemma 2 on the canonical pencils Γ_2+a_1b_1+(a_1+b_1+a_2+b_2)β and on 100 random type I pencils for each h. The largest slacks found are −4928, 2368, 3392, and 4416 for h=1,…,4, each below the level-two cost 0, 3072, 6144, and 6144 that the proof subtracts.

## 5. What remains

The hyperbolic case of rank four is open outside Theorems A and B. Precisely, the following is not excluded:

1. D_1 of degree two on the cosets of the radical, with polar forms R_e=R_0+Σe_iR_i taking at least three values. Equivalently the differences R_e−R_{e'} span at least two dimensions.
2. D_1 of degree three on the cosets, that is C ≠ 0, where C is the common cubic part.

In both, 128 ≤ t₀ ≤ 930.

For item 1 the tools of Section 4 extend as follows. With w_e=wt φ_e on the even slices, h_e the half rank of R_e, and D the common quartic form,

    Σ_{e in Ev}(28w_e+48n_4(e)) + 64 + 48Σ_{e in O} m(Γ(R_e)+D) ≤ 2S − 1536,

where n_4(e) ≥ m(D) on T-free even slices, S is bounded by Lemma 2 on classes of odd slices with a common transform support, and each odd slice contributes at most min(2304, 512·2^{h_e}). This is (4.2) of [A] with [A, Lemma 9]. With D=0 the net contribution 2S_e−48m(Γ(R_e)) of an odd slice is at most 1024, 2048, 3328, 3072, 2400 for h_e=0,…,4, so t₀ ≤ 656 whenever D=0. The bounds (m) apply to forms in any position, because m is invariant under linear changes of z and Γ(R)∘L ≡ Γ(LᵀRL) modulo cubics. The latter holds because the fourth part of z^N∘L is Σ_{N'} det(L_{N,N'})z^{N'} modulo two, and Pf((LᵀRL)_{N'})=Σ_N det(L_{N,N'})Pf(R_N), which is the coefficient identity of ω∧ω under Λ⁴L over the integers, divided by two. (P6) checks this covariance on random forms and matrices.
A classification of the affine maps e ↦ R_e into the alternating forms on F_2^8, up to the symmetries of Q and GL(8), is the natural next step. It is a finite problem, but not a small one.
The next layer is four values, the fibers of an affine map of F_2^4 onto F_2^2. The fibers contain (1,3), (3,1), (3,1), (3,1) or (2,2), (2,2), (2,2), (4,0) even and odd slices. The count used above for two nonzero values, applied to the half ranks of the four forms, leaves 103 and 65 of the 625 assignments (P8). These need the class bounds of Lemma 2 and the second digit, as in the proof of Theorem B.

For item 2 the level-one test gives no information for generic C, because the slice bounds of [A, Corollary 6] exceed the trivial bound. What is available is the count Σ_{e in Ev} wt(C+quadratic_e) ≤ 930, which bounds the second-order nonlinearity of C by 93, and the common sixth part C^{[2]} of the second digit from [A, Section 7].

**A first-digit survivor.** The pencil D_1=Γ_2+a_1b_1+(a_1+b_1+a_2+b_2)β with β of rank eight has t₀=480, and the best first-digit bound is S ≤ 9728 (trivial on the four odd slices with bent phase, 512 on the other two). Its level-one slack is 4416 ≥ 0. Theorem B excludes it only through the second digit. So the first-digit tests of [A] do not settle hyperbolic rank four.

## 6. Verification

Run, from this directory,

    python3 check_rank4.py

It needs Python 3 and NumPy, takes a few seconds, and ends with "all checks passed". The recorded run is the second part of [ranks10_checks.txt](ranks10_checks.txt), and [verify_ranks10.sh](verify_ranks10.sh) reproduces the whole transcript.

The items of the output:

* (P1) The quadric on F_2^4 and the restriction maps to Ev and O.
* (P2) The rank 286 of the monomials of degree at most 3 on the zeros of Q.
* (P3) The ground state: t₀=0, g=a_2b_2−a_1b_1, L=6144, also after random gauge terms.
* (P4) Λ for all 63 subsets of O by exhaustion over the sign vectors, the absence of flats in O, and the two-class maximum 48.
* (P5) The case ℓ=0: all 20 configurations with exactly one even slice that is not T-free (the point e_0 and the constant on it) have slack 1536−3648. As a sanity check, 300 random affine configurations have negative slack.
* (P6) The 30 nonconstant affine functions, with (R1) and (R2) for each of the 15 of type I, and (W), (X), (G) for every slope and every h. The Pfaffian formula of [A, Section 7] is checked on 20 random quadratics, and the covariance Γ(R)∘L ≡ Γ(LᵀRL) on 20 random pairs (R, L).
* (P7) The arithmetic of the proof of Theorem B, including the sixteen rank pairs for two nonzero values, and the level-one slacks of explicit pencils.
* (P8) Exploration only: the count of Section 5 for four values.

The slack computed by the program is 2S_max−1536−28t₀−64, where S_max is the smaller of L/8 and the sum over the classes of odd slices with equal transform support of the smaller of the bound of Lemma 2 and the trivial bound. Random sampling in (P5) and (P7) is a sanity check and is not part of the proofs. The proofs use only the exhaustive items.
