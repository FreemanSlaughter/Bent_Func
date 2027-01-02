# Rank two forces a constant second difference, closing 920

Proved here: the lemma on rank two and the exclusion of the last type at 920, so **w≤912**. **Refereed: confirmed**, see the [review page](reviews.md#the-rank-two-lemma-and-the-last-type-at-920), which also lists the repairs made after the review. Still scratch: the analysis of 912 and below, summarized in the last section.

**If Ξ has rank two, the double contraction of A along its image vanishes.** In the notation of [upper712.md](upper712.md) the second difference of the phase q along the plane V=im Ξ is therefore constant. This excludes the last type at 920, with even spectrum, rank two, p=512, D=412, c=100 and b equal to 4 or 8. Hence the auxiliary cubic residue has **weight at most 912**. The lemma also shows that the nonzero double contraction studied in the 928 section of [upper712.md](upper712.md#excluding-simple-contractions-of-a) never occurs. It gives two uniform inequalities for rank two with p=512.

## The lemma

Work in the squarefree algebra over F₂ on eleven bits, where a product of monomials sharing a variable is zero. All forms commute. For a vector w the contraction i_w removes one variable of w from a monomial in all possible ways. It is a derivation:

    i_w(fg) = (i_w f)g + f(i_w g).

For disjoint monomials this is the usual product rule, since each variable of w in fg lies in exactly one factor. For monomials sharing two or more variables both sides vanish. For monomials sharing exactly one variable the two terms on the right are equal and cancel.

For a three-form A and k≥1 we have

    i_w(A^[k]) = (i_w A) A^[k−1].

Expand the right side over triples (m,v,S), where m is a triple of A, v is a variable of w in m, and S is a set of k−1 disjoint triples of A. The term is the product of m with v removed and the triples of S. It vanishes unless m meets the union of S in at most the variable v. If m is disjoint from the union we obtain exactly the terms on the left. Otherwise m meets exactly one triple m' of S, in the variable v. Exchanging m and m' gives the same monomial. This exchange is an involution on the remaining terms without fixed points, since m' lies in S and m does not, so these terms cancel in pairs.

**Lemma.** Let A be a three-form on eleven bits whose third divided power A^[3] is the product of nine independent covectors a₁,…,a₉, and let h₁,h₂ span their common kernel V. Then the linear form ℓ=i_{h₂}i_{h₁}A vanishes.

*Proof.* Put Pⱼ=i_{hⱼ}A. Every h in V annihilates all aᵢ, so i_h A^[3]=0. The rule above gives

    0 = i_{hⱼ}A^[3] = Pⱼ A^[2],     0 = i_{h₂}i_{h₁}A^[3] = ℓA^[2] + P₁P₂A.

Multiply the last identity by i_wA for an arbitrary vector w. By the rule, A^[2]·i_wA=i_w(A^[3]) and A·i_wA=i_w(A^[2]). By the derivation property and P₁A^[2]=0,

    P₁·i_w(A^[2]) = i_w(P₁A^[2]) + (i_wP₁)A^[2] = (i_wP₁)A^[2].

Hence

    0 = ℓ·i_w(A^[3]) + (i_wP₁)·P₂A^[2] = ℓ·i_w(A^[3]).

Choose w with aⱼ(w)=1 and aᵢ(w)=0 for i≠j. Then i_w A^[3] is the product of the eight aᵢ with i≠j. Its product with ℓ vanishes only if ℓ lies in their span. The intersection of these spans over all j is zero, so ℓ=0. ∎

When rank Ξ=2 the hypothesis holds with V=im Ξ, since A^[3] is then a volume on the annihilator of V as noted in [upper712.md](upper712.md#excluding-simple-contractions-of-a). Write the phase in coordinates z,t along a basis of V as

    q = f(x) + z l(x) + t m(x) + zt n(x)

as in [upper960.md](upper960.md#a-common-zero-second-difference). The lemma says that the linear part L of n is zero. That note obtained L=0 only for two directions of minimum weight. In general the second difference Δ_{h₁}Δ_{h₂}q is the constant n=κ.

## Closing 920

By [upper712.md](upper712.md#excluding-b10) the only type left at 920 has rank Ξ two, p=512, D=412 and c=100. There V is also the direction of the four-point fibres in the p=512 comparison. The pointwise slacks of that comparison add up to exactly

    12(41216−84D−65c) = 1296.

Every fibre has sign product (−1)^κ, also after modulation, because a character has product one on every coset of V. The price of a constant product is computed in [upper712.md](upper712.md#using-the-small-slack).

* If κ=0 every fibre has positive product and costs at least 24c' in slack. The total is at least 24c=2400.
* If κ=1 every fibre sum S_F of the modulated signs is ±2. Projection onto the odd nine-flat L gives Σ_L x²=Σ_F S_F²/2=1024. A spectral position costs at least 28(h−|v|), where h=1 on L and h=x²/4 off L. The spectral slack is therefore at least 28(512+(4096−1024)/4−1230)=1400.

Both prices exceed 1296. This proves **w≤912**.

## Uniform consequences at rank two

For rank two and p=512 at any weight the same two prices give

    84D+67c ≤ 41216        if κ=0,
    497D+390c ≤ 243712     if κ=1.

The first is 12(41216−84D−65c)≥24c. The second is 12(41216−84D−65c)≥28(1280−1024−D/2), using Σh=1280 and wt v=1024+D/2. Neither excludes 912 by itself. For example D=404 and c=100 satisfy both.

## Verification

Run `python3 -B check_top9_even920.py` with assertions enabled, or `bash verify_top9_even.sh` to compare with the [transcript](top9_even920_checks.txt). It takes about two seconds. The checker imports nothing from the repository.

* The derivation rule, the contraction rule for A^[2] and A^[3], and the two displayed identities of the proof are tested on 40 random dense forms, with three choices of w, h₁, and h₂ for each. This is a sanity check of the algebra, which is proved above in general.
* Among 6000 random sparse three-forms it finds 1688 with rank Ξ two and checks ℓ=0 along the radical. It repeats this after 60 random linear changes of coordinates, giving dense forms. Of the 1688 forms, 558 are nontrivial, in the sense that no nonzero vector of V annihilates A, and so are 22 of the 60 images. In the other cases ℓ=0 for a trivial reason, and the checker asserts a floor on the nontrivial counts. As a control, a second direction outside the radical gives a nonzero double contraction in 794 cases.
* For 150 random R on nine bits with R^[3] the full volume and random P with PR^[2]=0 it solves the linear system PQR+ℓR^[2]=0, QR^[2]=0 over all pairs (Q,ℓ). Every solution has ℓ=0. As a control, dropping the condition QR^[2]=0 allows ℓ≠0 in all 150 cases.
* All 16·625 fibre states satisfy the fibre inequality. The least ratio of slack to c' over the 5000 positive products with c'>0 is computed exactly and equals 24, so the constant 25 fails.
* All x with |x|≤64 and v in {−1,0,1} satisfy the spectral inequality. The least ratio of slack to h−|v| over the states with h>|v| is computed exactly and equals 28, so the constant 29 fails. The range is complete since Σx²=4096.
* The summed slack equals 12(41216−84D−65c) identically, and the numbers 1296, 2400 and 1400 are recomputed in exact arithmetic. The pointwise checks and the summation use one table of coefficients, and the costs use the two computed minima and the same function h. The checker asserts that the fibre brackets and the even-x spectral terms are tied as the projection requires. The projection identity used for Σ_L x² is tested exactly on random functions.

## Scratch findings for the lower weights

These were found while the 920 type was still open. They are not needed for 920 any more and none of them is proved in the repository yet.

* In the p=512 comparison a fibre containing an entry G=2 costs at least 1040 in slack (scratch enumeration). With slack below 1040 this gives z₁=0.
* A linear program in the fibre and spectral variables was feasible for the 920 type while the lemma was unknown. It is not needed now.
* For rank two the lemma reduces the fibre sign patterns to two global alternatives. The analysis of the remaining even types at 912 is in progress.
