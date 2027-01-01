# Degree ten: the framework for every parity rank and type

This note sets up the degree-ten case for every polar rank 2k of the parity Q and every weight type, in the spirit of [the degree-eleven guide](../degree11/allranks.md).
It derives the digit structure of Y=W/8, the two Parseval defect identities with their local costs, the complete Fourier bound for the budget, and lower bounds for the costs from forced top parts.
It then lists all seventeen (rank, type) cases with the necessary ranges that remain.
No case other than rank two of hyperbolic type, already excluded in [hyperbolic.md](hyperbolic.md), is excluded here.
Section 8 shows that this is not a defect of the bookkeeping: in every one of the seventeen cases there are pairs (Q, first digit) that pass every level-zero and level-one test of this note. The known exclusion of rank two uses the second digit, whose structure on the cosets of the radical is Lemma 9.
The first results of that kind beyond rank two are in [rank4.md](rank4.md).

Everything is proved here, cited to a published theorem, or checked by [check_ranks10.py](check_ranks10.py).
Each statement says which.
All transforms are unnormalized.

## 1. Setting

Let f be a Boolean function on x in F_2^12, F=(−1)^f, and W(a)=Σ_x F(x)(−1)^{a·x}.
Hypothesis (D10): deg f ≤ 10 and wt f ≡ 0 mod 4.
A balanced function of degree ten satisfies (D10).
(D10) is invariant under invertible affine substitutions in x and under addition of affine functions: for affine l, wt(f+l)=wt f+wt l−2wt(fl), wt l is 0, 2048, or 4096, and wt(fl) is even because deg(fl) ≤ 11.

Put Y=W/8 and write a^S for the monomial Π_{i in S} a_i in the frequency bits.

**Lemma 1.** Assume (D10).
(a) Y is integer valued and Y=Σ_S y_S a^S with integers y_S=(−2)^{|S|}c_S/8, where c_S is the sum of F over the flat {x_i=1 for i in S}.
(b) 2^{|S|−2} divides y_S for 2 ≤ |S| ≤ 11, and y_S=±512 for |S|=12.
(c) For |S|=2, y_S is congruent modulo two to the coefficient of x^{[12]∖S} in f.

*Proof.* Since (−1)^{a_i x_i}=1−2a_i x_i, W(a)=Σ_x F(x)Π_i(1−2a_i x_i)=Σ_S(−2)^{|S|}c_S a^S.
For |S| ≤ 11 the number c_S is a sum of an even number of signs, so y_S=±2^{|S|−2}(c_S/2) for |S| ≥ 2. This is (b).
y_∅=(4096−2wt f)/8 is an integer by (D10). For S={i}, c_S=2048−2wt(f x_i) and wt(f x_i) is even, so y_S=−c_S/4 is an integer. This is (a).
For |S|=2, y_S=c_S/2=512−wt(f x^S), and wt(f x^S) mod 2 is the coefficient of x^{[12]} in f x^S, which is the coefficient of x^{[12]∖S} in f because deg f ≤ 10. ∎

So Q=Y mod 2 is a quadratic function of a, and its polar form is dual to the degree-ten part of f.
The polar form is nonzero exactly when deg f=10. Its rank is 2k with 1 ≤ k ≤ 6.

## 2. Digits

For an integer X let digit_j(X) be its binary digit of weight 2^j in two's complement, so that X ≡ Σ_{j<m} 2^j digit_j(X) mod 2^m.
Put D_j=digit_j(Y), a Boolean function of a. D_0=Q.

**Lemma 2 (carries).** Let x_v in {0,1} and p_v ≥ 0 for v in a finite set V, and X=Σ_v 2^{p_v}x_v. Then digit_j(X) ≡ Σ_U Π_{v in U} x_v mod 2, the sum over the subsets U of V with Σ_{v in U} 2^{p_v}=2^j.

*Proof.* By Lucas, digit_j(X) ≡ C(X,2^j). X counts the elements of a disjoint union of blocks, one block of size 2^{p_v} for each v with x_v=1. By Vandermonde, C(X,2^j)=Σ Π_v C(2^{p_v}x_v,m_v) over all (m_v) with Σm_v=2^j. C(2^p,m) is odd only for m=0 and m=2^p. ∎

**Normal form.** Fix m ≤ 9. Let y_{S,j} be the binary digits of the residue of y_S modulo 2^m and B_j=Σ_S y_{S,j}a^S. Then Y ≡ Σ_{j<m}2^j B_j mod 2^m. By Lemma 1(b), B_j is a sum of distinct monomials of degree at most j+2 for j ≤ 8. Write e_s(B) for the elementary symmetric function of degree s of the monomials of B, reduced modulo two. As a function of a it is C(B(a),s) mod 2, where B(a) is the integer value.

**Theorem 1 (digits).** Assume (D10).
(a) D_1=e_2(B_0)+B_1 and D_2=e_4(B_0)+e_2(B_1)+B_2+e_2(B_0)B_1.
(b) deg D_j ≤ 2^{j+1}, and D_j ≡ e_{2^j}(B_0) modulo polynomials of degree less than 2^{j+1}.

*Proof.* Apply Lemma 2 to the monomials of the B_i, a monomial of B_i having position i. The subsets of total weight 2 are two monomials of B_0 or one of B_1. Those of weight 4 are four of B_0, two of B_0 and one of B_1, two of B_1, or one of B_2. This is (a).
A monomial at position p has degree at most p+2 ≤ 2^{p+1}, with equality only for p=0. So a product over U has degree at most Σ2^{p_v+1}=2^{j+1}, and degree exactly 2^{j+1} forces U to consist of 2^j monomials of B_0. This is (b). ∎

The program checks (a), the analogous ten-term formula for D_3, and the degree bounds deg B_j ≤ j+2 for j ≤ 3 on random samples (section B of the program). With the carry term e_2(B_0)B_1 left out the check fails, as it should.

## 3. Adapted coordinates

An invertible affine change of the frequency coordinates a=Ma'+t replaces f by f'(x)=(f+t·x)(M^{−T}x), since W_f(Ma'+t)=W_{f'}(a'). This preserves (D10) and the multiset of values of W. It does not preserve balance (see the remark below).
By Dickson's theorem (MacWilliams and Sloane, The Theory of Error-Correcting Codes, ch. 15, §2) there are coordinates a=(a_1,b_1,…,a_k,b_k,z), z in F_2^{12−2k}, with

    Q = a_1b_1+…+a_kb_k + εz_1 + δ,   (ε,δ) in {(0,0),(0,1),(1,0)}.

We call the three types hyperbolic (H), elliptic (E), and balanced (B). Their weights are 2048−2^{11−k}, 2048+2^{11−k}, and 2048. For k=6 there is no radical and only H and E occur. This gives seventeen cases.
For k=1 the types are the parities ab, a+b+ab, and ab+c of [hyperbolic.md](hyperbolic.md), [elliptic.md](elliptic.md), and [balanced2.md](balanced2.md).

*Remark on the origin.* Balance gives Y(0)=0 in the original coordinates. After the change of coordinates this reads Y(a_0)=0 for one point a_0, which is not known. Necessarily Q(a_0)=0 and D_1(a_0)=D_2(a_0)=0.

Let e=(a_1,…,b_k), u=Σa_ib_i as an integer, q=u+εz_1+δ as an integer, and

    Γ_m = C(u,m) mod 2 = Σ_{i_1<…<i_m} a_{i_1}b_{i_1}⋯a_{i_m}b_{i_m}.

Γ_m is a form of degree 2m in e, zero when m>k. By Lucas, Γ_1Γ_2=Γ_3 and Γ_1Γ_4=Γ_5 as functions.
In adapted coordinates B_0=q, because the algebraic normal form of Q is unique. Hence e_2(B_0)=Γ_2+(εz_1+δ)Γ_1 and e_4(B_0)=Γ_4+(εz_1+δ)Γ_3.

**Corollary 2 (adapted digits).** In adapted coordinates:
(i) D_1=Γ_2+c with deg c ≤ 3.
(ii) D_2 has degree at most 8 and eighth part Γ_4.
(iii) T₀=(1+Q)D_1, the indicator of {Y ≡ 2 mod 4}, has degree at most 6 and sixth part Γ_3. For k ≤ 2 its degree is at most 5.
(iv) Q(D_1+D_2), the indicator of {Q=1, rY ≡ 5 mod 8} with r=(−1)^{D_1}, has degree at most 10 and tenth part Γ_5.
(v) (1+Q)(1+D_1)D_2 is the indicator of {Y ≡ 4 mod 8}.

*Proof.* (i) and (ii) are Theorem 1 with the formulas for e_2(B_0) and e_4(B_0). For (iii), (1+Q)D_1=(1+Γ_1+εz_1+δ)(Γ_2+c)=Γ_3+(terms of degree ≤ 5). For (iv), Q(D_1+D_2)=(Γ_1+εz_1+δ)(Γ_4+terms of degree ≤ 7)=Γ_5+(terms of degree ≤ 9). The descriptions as indicators are direct. On Q=1, Y ≡ 1 mod 4 exactly when D_1=0, so rY ≡ 1 mod 4, and digit_2(rY)=D_2 or 1+D_2 according to D_1=0 or 1. ∎

The cubic c is the unknown of the first digit. Its cubic part is tied to the degree-nine part of f, and no further restriction on c follows from the digit structure.

**Lemma 3 (gauge).** For t in F_2^12, the translate f(x+t) has Walsh transform (−1)^{a·t}W(a), and f+1 has −W. Both operations preserve balance, the degree, the multiset of |W|, and Q. They replace D_1 by D_1+Q·(a·t) and D_1+Q. So c is determined by the spectrum only modulo Q·Aff, and T₀ is unchanged.

*Proof.* −Y ≡ Y+2 mod 4 for odd Y and −Y ≡ Y mod 4 for even Y. ∎

Sections A and B of the program check Corollary 2 and Lemma 3 on samples in each of the seventeen cases.

**Proposition 3' (rigidity, computer-verified).** In the cases (1,H), (2,H), (3,H), (3,B), and all cases with k ≥ 4, every cubic that vanishes on {Q=0} lies in Q·Aff. So in these twelve cases T₀ determines D_1 up to the gauge, and every first-digit quantity, in particular the norm L of Section 5, is a function of T₀. In the cases (1,E), (1,B), (2,E), (2,B), and (3,E) the space of cubics vanishing on {Q=0} has dimension 123, 31, 49, 17, and 21, against 13 for Q·Aff.

This is section H of the program: the rank of the 299 monomials of degree at most 3 on the zeros of Q. The same section gives the analogous dimensions for {Q=1}. For (2,H) a proof by hand is in [rank4.md](rank4.md), Proposition 1.

## 4. Parseval defects and local costs

From now on assume in addition that |W| ≤ 72 and that f is balanced. Then |Y| ≤ 9, |Y| ≤ 8 on Q=0, ΣY²=2^18, and Y(a_0)=0.
Write n_j for the number of points with |Y|=j, and

    t₀ = n_2+n_6 = wt T₀,    w₁ = n_3+n_5 = wt Q(D_1+D_2),    S = Σ_{Q=1} rY.

On Q=1 the values of rY are 9, −7, 5, −3, 1 for |Y|=9, 7, 5, 3, 1, so S=9n_9−7n_7+5n_5−3n_3+n_1.

**Level zero.** Σ_{Q=0}(64−Y²)+Σ_{Q=1}(81−Y²)=17·wt Q.

**Level one.** Σ_{Q=0}(64−Y²)+Σ_{Q=1}(64−(rY−1)²)=2S−wt Q.

Both follow from ΣY²=2^18=64·4096. All summands are nonnegative. The local costs are

| |Y| even | 8 | 6 | 4 | 2 | 0 | | |Y| odd | 9 | 7 | 5 | 3 | 1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| both levels | 0 | 28 | 48 | 60 | 64 | | level zero | 0 | 32 | 56 | 72 | 80 |
| | | | | | | | level one | 0 | 0 | 48 | 48 | 64 |

The difference of the two identities is Σ_{Q=1}(18−2rY)=18wt Q−2S. So the levels carry the same local information, and level one becomes stronger only through an upper bound for S that is better than the trivial S ≤ 9wt Q.

With E=28n_6+60n_2+48n_4+64n_0 ≥ 28t₀+48n_4+64 the identities give

    (4.1)  28t₀ + 48n_4 + 64 + 32n_7 + 56n_5 + 72n_3 + 80n_1 ≤ 17 wt Q,
    (4.2)  28t₀ + 48(n_4+w₁) + 64 + 64n_1 ≤ 2S − wt Q,
    (4.3)  t₀ ≤ (17 wt Q − 64)/28,
    (4.4)  n_9 ≥ (15 wt Q + 64 + 28t₀)/32.

(4.4) holds because every odd point with |Y|<9 costs at least 32 in (4.1).
Section D of the program enumerates the local states.

## 5. The budget

**Lemma 4 (L1 principle).** For every real function g on F_2^12, Σ_a g(a)Y(a)=(1/8)Σ_x ĝ(x)F(x). Hence |Σ gY| ≤ ‖ĝ‖₁/8, with equality for the sign function F=sign ĝ.

*Proof.* Σ_a g(a)W(a)=Σ_x F(x)Σ_a g(a)(−1)^{a·x}. ∎

The lemma uses only that Ŷ=512F has constant modulus. Since the bound is attained by a sign function, every bound for a linear functional of Y that uses only this fact is implied by Lemma 4. This covers every argument that slices Y and compares the slice transforms, including the joint constraints of Lemma 7 below.

**Corollary 5 (level-one test).** Let g=Q(−1)^{D_1} and L=‖ĝ‖₁. Then S ≤ L/8, L is invariant under the gauge of Lemma 3, and by (4.2)

    L ≥ 4wt Q + 256 + 112t₀ + 192(n_4+w₁).

More generally, for every real h, S ≤ ‖ĥ‖₁/8+9‖g−h‖₁. This is Lemma 4 for h and the bound |Y| ≤ 9 for g−h. We call it the split bound.

The gauge invariance holds because a character translates ĝ and a global sign negates it.

**Corollary 6 (slices).** Let A be a flat of dimension d and ρ a sign function on A. Put λ(ρ)=2^{−d}‖ρ̂‖₁, the transform being taken on A in any affine coordinates. Then |Σ_A ρY| ≤ 512λ(ρ). Here 1 ≤ λ ≤ 2^{d/2}, λ=1 for characters, and λ=2^h for a quadratic phase of polar rank 2h, whose transform has modulus 2^{d−h} on a flat of dimension 2h and vanishes elsewhere.

*Proof.* In coordinates with A={e=e_0}, the transform of g=ρ1_A at (η,ζ) is (−1)^{η·e_0}ρ̂(ζ), so ‖ĝ‖₁=2^{12−d}‖ρ̂‖₁. ∎

The trivial bound on A is 9·2^d, so a single slice bound helps only when λ<9·2^{d−9}.
For the cosets of the radical in types H and E, d=12−2k. A single coset bound helps for quadratic phases of rank at most 8 when k=1, of rank at most 4 when k=2, for affine phases when k=3, and never when k ≥ 4. For k ≥ 4 only joint bounds over several cosets can help.

**Lemma 7 (types).** Split a=(e,z) with e in F_2^m and x=(η,ζ) accordingly. Then Σ_z Y(e,z)(−1)^{ζ·z}=2^{9−m}W_{F_ζ}(e), where F_ζ(η)=F(η,ζ) is a sign function of m variables and W_{F_ζ} its Walsh transform.

*Proof.* Σ_z(−1)^{z·(x_z+ζ)} vanishes unless x_z=ζ. ∎

For m=2 the four slice transforms at a frequency ζ are (±512,0,0,0) in some position or four values ±256 with an odd number of minus signs. In general, for g(e,z) with partial transform g̃(e,ζ) in z, ‖ĝ‖₁=Σ_ζ‖g̃(·,ζ)^‖₁ with transforms of m-variable functions on the right. This is the form in which Lemma 4 is used in [rank4.md](rank4.md).

Section C of the program checks Lemma 4 with its extremal sign, the gauge invariance, Corollary 6 for characters, random signs, and bent phases on flats of dimension 4, 6, and 8, and Lemma 7 for m=2, 4, 6.

## 6. Lower bounds for the costs

**Lemma 8 (pairing bound).** Let h be a Boolean function on F_2^n of degree at most d, with part h_d of degree d. For i+j=n−d let M_{i,j} be the matrix over F_2 whose rows and columns are the monomials μ of degree i and μ' of degree j, with entry 1 exactly when μ and μ' are disjoint and the complement of μ∪μ' is a monomial of h_d. Then

    wt h ≥ Σ_{i=0}^{n−d} rank M_{i,n−d−i}.

*Proof.* Let G(μ,μ')=Σ_x h(x)μ(x)μ'(x) mod 2 for monomials of degree at most n−d. G is the Gram matrix of the evaluation vectors on the support of h, so rank G ≤ wt h. The sum of a Boolean function over F_2^n is its coefficient of x^{[n]}. The coefficient of x^{[n]} in hμμ' counts the monomials ν of h with ν∪μ∪μ'=[n]. Since |ν| ≤ d, there is none if |μ|+|μ'|<n−d, and for |μ|+|μ'|=n−d the three sets must be disjoint with |ν|=d. So G is block anti-triangular in the grading by degree with anti-diagonal blocks M_{i,n−d−i}. Choose in each of these blocks a nonsingular square submatrix of full rank, with rows of degree i and columns of degree n−d−i. The submatrix of G on all chosen rows and columns is block triangular with these nonsingular blocks on the diagonal, because the block with rows of degree i and columns of degree j vanishes when i+j<n−d. So rank G ≥ Σ rank M_{i,n−d−i}. ∎

Section E of the program computes the block ranks. It also checks the chain (block sum) ≤ rank G ≤ wt h on 300 cubics in six variables, with equality for x_1x_2x_3, and shows that the bound fails for a function of higher degree.

**Consequences.** By Corollary 2 and Lemma 8:

| k | 3 | 4 | 5 | 6 |
|---|---|---|---|---|
| t₀ ≥ | 64 | 160 | 264 | 364 |
| w₁ ≥ | 0 | 0 | 4 | 14 |

The bounds for t₀ are 2^{12−2k} times the bounds 1, 10, 66, 364 for the restriction of Γ_3 to the 2k pair coordinates. For k=6 the block ranks are 1, 12, 65, 208, 65, 12, 1.
For k ≤ 2, T₀ has degree at most 5, so t₀=0 or t₀ ≥ 128 (minimum distance of the Reed–Muller code of order 5, MacWilliams and Sloane, ch. 13), and t₀ ≡ 0 mod 4 by McEliece's theorem, which says that the weights of RM(r,m) are divisible by 2^{⌈m/r⌉−1} (R. J. McEliece, Weight congruences for p-ary cyclic codes, Discrete Math. 3 (1972), 177–192). For all k, t₀ and w₁ are even, because a function of degree less than 12 has even weight.

## 7. The second digit on cosets of the radical

Let ι denote the index coordinates: ι=e for types H and E, and ι=(e,z_1) for type B. Let z now denote the remaining coordinates. On a slice {ι fixed} the parity Q is constant.
For a polynomial φ in z let e_2(φ) be the sum of the products μμ' over the unordered pairs of distinct monomials of φ, reduced to a Boolean function.

**Lemma 9 (second digit on slices).** There is a quartic form D in z such that for every ι the restrictions φ_ι=D_1(ι,·) and D_2(ι,·) satisfy

    D_2(ι,z) = e_2(φ_ι)(z) + D(z) + κ_ι(z),   deg κ_ι ≤ 3.

*Proof.* Use D_2=e_4(B_0)+e_2(B_1)+B_2+e_2(B_0)B_1. On a slice, B_0=q is a constant, so the first and last terms are a constant and a cubic. The fourth part of B_2 in z comes from its monomials in z alone. Call it D. It does not depend on ι.
Let m_N(ι) be the number of monomials ι^M z^N of B_1 with ι^M=1. On the slice, e_2(B_1)=Σ_{N<N'}m_Nm_{N'}z^{N∪N'}+Σ_N C(m_N,2)z^N. The first sum is e_2 of the reduced polynomial ψ_ι=B_1(ι,·) and the second has degree at most 3. Finally φ_ι=ψ_ι or ψ_ι+1, and toggling the constant monomial of ψ changes e_2(ψ) by the sum of the other monomials of ψ, which has degree at most 3. ∎

The cubic part C of φ_ι in z does not depend on ι, because the monomials z^N with |N|=3 of c have constant coefficients. So the sixth part of e_2(φ_ι) is the divided square C^{[2]}, the sum of the products of the unordered pairs of disjoint monomials of C, and it is common to all slices.
If C=0, let R_ι be the polar matrix of φ_ι, an affine function of ι. Then e_2(φ_ι) ≡ Γ(R_ι) modulo cubics, where

    Γ(R) = Σ_{|N|=4} Pf(R_N) z^N,   Pf(R_{ijkl}) = R_{ij}R_{kl}+R_{ik}R_{jl}+R_{il}R_{jk},

because a monomial z^N of degree four arises from the splittings of N into two quadratic monomials of φ_ι.

**Level-two costs.** For a quartic form X in z let m(X) be the least weight of a function X+κ with deg κ ≤ 3. Then m(X)=0 only for X=0, and otherwise m(X) ≥ 2^{d−4} on d variables. Assume C=0.
On a slice in Q=1 the points with |Y| in {3,5} are the ones of D_1+D_2, a quartic with fourth part Γ(R_ι)+D. There are at least m(Γ(R_ι)+D) of them, each costing 48 in (4.2) and at least 56 in (4.1).
On a slice in Q=0 with φ_ι=0 the points with |Y|=4 are the ones of D_2, a quartic with fourth part D. There are at least m(D) of them, each costing 48.
For the form R with h pairs in standard position on d variables, Lemma 8 gives m(Γ(R)) ≥ 2^{d−2h}·(1, 8, 46, 232) for h=2, 3, 4, 5 (section E of the program).

**Remark (the even side at level two).** On the points with Y ≡ 2 mod 4 put r'=(−1)^{D_2}. Then r'Y is 2 or −6, so (Y+2r')²=16 there, and Σ_{T₀=1} r'Y=2n_2−6n_6=8n_2−6t₀. By Lemma 4 for g=T₀(−1)^{D_2},

    n_2 ≥ (6t₀ − ‖ĝ‖₁/8)/8.

A point with |Y|=2 costs 60 and not 28. So when T₀(−1)^{D_2} has small spectral norm the cost of the first digit rises from 28t₀ towards 52t₀. This inequality is not used in the archive so far. Section D of the program checks its local states.

The level-two costs above are the mechanism by which [hyperbolic.md](hyperbolic.md) excludes its last case. Section B of the program checks Lemma 9 on every slice of every adapted sample with at least four free coordinates. Without the term e_2(φ_ι) the fourth parts differ between slices, as the program confirms.

## 8. The seventeen cases

The table collects the necessary conditions of Sections 4 and 6. Every case in addition must pass the level-one test of Corollary 5 and the level-two costs of Section 7.

| k | type | wt Q | points with Q=0 | t₀ from | t₀ to | w₁ ≥ | n_9 ≥ | status |
|---|---|---|---|---|---|---|---|---|
| 1 | H | 1024 | 3072 | 0 | 619 | 0 | 482 | excluded, [hyperbolic.md](hyperbolic.md) |
| 1 | E | 3072 | 1024 | 0 | 1024 | 0 | 1442 | open, partial results in elliptic*.md |
| 1 | B | 2048 | 2048 | 0 | 1241 | 0 | 962 | open, partial results in balanced*.md |
| 2 | H | 1536 | 2560 | 128 | 930 | 0 | 722 | open, t₀=0 and first digits with at most two polar forms excluded in [rank4.md](rank4.md) |
| 2 | E | 2560 | 1536 | 0 | 1536 | 0 | 1202 | open |
| 2 | B | 2048 | 2048 | 0 | 1241 | 0 | 962 | open |
| 3 | H | 1792 | 2304 | 64 | 1085 | 0 | 842 | open |
| 3 | E | 2304 | 1792 | 64 | 1396 | 0 | 1082 | open |
| 3 | B | 2048 | 2048 | 64 | 1241 | 0 | 962 | open |
| 4 | H | 1920 | 2176 | 160 | 1163 | 0 | 902 | open |
| 4 | E | 2176 | 1920 | 160 | 1318 | 0 | 1022 | open |
| 4 | B | 2048 | 2048 | 160 | 1241 | 0 | 962 | open |
| 5 | H | 1984 | 2112 | 264 | 1202 | 4 | 932 | open |
| 5 | E | 2112 | 1984 | 264 | 1280 | 4 | 992 | open |
| 5 | B | 2048 | 2048 | 264 | 1241 | 4 | 962 | open |
| 6 | H | 2016 | 2080 | 364 | 1221 | 14 | 947 | open |
| 6 | E | 2080 | 2016 | 364 | 1260 | 14 | 977 | open |

The upper end of t₀ is (4.3), capped by the number of points with Q=0. For k ≤ 2 the value t₀=0 is allowed by the digit structure and otherwise t₀ ≥ 128. The lower end 128 for (2,H) is Theorem A of [rank4.md](rank4.md). The bound for n_9 is (4.4) with t₀=0.
In the hyperbolic cases of low rank the upper end is a real restriction: the fraction of the quadric {Q=0} on which Y ≡ 2 mod 4 is at most 0.20, 0.36, 0.47, 0.53, 0.57, 0.59 for k=1,…,6.

**What the first digit can and cannot do.** Section G of the program evaluates the level-one test for explicit first digits. The slack is 2S_max−wt Q−28t₀−64, where S_max is the least of 9wt Q, L/8, and the split bound with h equal to g on the odd slices whose first digit is affine in the free coordinates.

* The model Y ≡ q mod 4, that is B_1=0, fails in all seventeen cases.
* The model Y ≡ q+2 mod 4 fails in thirteen cases and passes in (4,E), (5,E), (6,H), and (6,E).
* In every one of the seventeen cases some explicit first digit passes. One family that passes in sixteen cases is the pencil D_1=Γ_2+c_0+ℓβ, where ℓ is the sum of the pair coordinates plus a constant (plus z_1 in some balanced cases), β is a quadratic of full rank in the remaining coordinates, and c_0 is 0, a_1b_1, or a_1b_1(1+z_1). The parameters and slacks are in the transcript. For (6,H) the second model passes.

The case (1,H) is among those with a passing first digit: the pencil with t₀=496 has slack 3456. It is excluded in [hyperbolic.md](hyperbolic.md) by the second digit, through the argument recalled after Lemma 9. So the first-digit tests of this note exclude no case, and the pairs listed by the program are the first test objects for any second-digit argument.
These statements concern the tests of this note only. A pair that passes is not claimed to come from a function.

## 9. A sampling lemma

The program needs samples of each type. It uses the following fact.

**Lemma 10.** Let f satisfy (D10), and let V=p+⟨w,v_2,v_3⟩ be a three-dimensional flat on which f equals one exactly at p and p+w. Then f'=f+1_V satisfies (D10), has the same degree-ten part, and Y' ≡ Y+1+a·w mod 2.

*Proof.* 1_V has degree nine and wt f'=wt f+8−4. With F=−1 at p and p+w and F=1 on the rest of V, Σ_{x in V}F(x)(−1)^{a·x}=(−1)^{a·p}(8·[a ⊥ ⟨w,v_2,v_3⟩]−4·[a·w=0]), and W'−W is −2 times this. ∎

With w supported on the radical coordinates this removes the linear part of Q on the radical, and with w on the pair coordinates it can change the type between H and E. The program asserts the parity change for every modification it makes.

## 10. Verification

Run, from this directory,

    python3 check_ranks10.py

It needs Python 3 and NumPy, takes a few seconds, and ends with "all checks passed". Compare the output with [the recorded run](ranks10_checks.txt). [verify_ranks10.sh](verify_ranks10.sh) runs this program and the one for [rank4.md](rank4.md) and compares both with the transcript.
The helper functions are in [ranks10_lib.py](ranks10_lib.py). All arrays are 64-bit signed integers.

What the program establishes, by section:

* A. Weights of the seventeen normal forms, the digits of q, and the identities Γ_1Γ_2=Γ_3 and Γ_1Γ_4=Γ_5.
* B. On 8 random samples per rank in random coordinates and 8 per case in adapted coordinates: Lemma 1, Theorem 1 with the formula for D_3, Corollary 2, Lemma 9, and Lemma 10. Negative controls: odd weight, weight 2 mod 4, degree eleven, and a wrong carry formula are all detected.
* C. On the same samples: the two defect identities for arbitrary integral Y, Lemma 4 with its extremal sign, Lemma 3, Corollary 6, and Lemma 7.
* D. The local cost tables.
* E. The block ranks of Lemma 8 for Γ_3, Γ_5, and the divided squares, with a six-variable cross-check and a negative control.
* F. The table of Section 8.
* G. The level-one test for the model first digits of Section 8.
* H. The dimensions of Proposition 3'.

The samples satisfy (D10) but not the bound |W| ≤ 72, so the program checks the identities, which hold without the bound, and the local inequalities on the local states.
