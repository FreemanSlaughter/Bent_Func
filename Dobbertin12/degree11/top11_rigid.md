# The rigid case I of the cell (5,0): the 16-digit and the levels of ζ

**Work in progress. Not refereed.** Proved here, with exact certificates: in the cell (5,0), w≤844 at t=992 and w≤888 at t=1056. Scratch: the sensitivity table and the outlook at the end.

## Result

Use the [rank-ten normalization](allranks.md), the notation of [r10pairs.md](r10pairs.md), the cubic split of [top11_rows.md](top11_rows.md), and the level-gap split of [top11_gap.md](top11_gap.md). So e=0, T=q on ten core bits, n=wt q, F=A+zM, J=B+zL, P is the common polar of M and L, and ζ=f+u+qm on each side.

**Theorem (computer-verified).** In the cell (i,j)=(5,0) we have w≤844 at t=992 and w≤888 at t=1056.

The previous bounds were 848 and 896, by Theorem 1 of top11_gap.md. The new bounds equal those of the cell (4,1) in Theorem 2 there, which a referee has confirmed. So if this note holds, the column maxima at t=992 and t=1056 are 844 and 888, reached in both (5,0) and (4,1). The next cell is (5,1), at 828 and 872.

## What changes, for merging

The certificate is top11_gap.json with one part replaced. Everything else is reused and checked again.

* **Leaf.** Only the case I trees of the non-record leaves change. A non-record leaf has the row 'Anon', Σ_{X, q=0} f≥90 at t=992 and ≥86 at t=1056. There are four such weight leaves at each t, all with wt(q+M)=0, that is M=q.

  | t | Non-record weight leaves (wt M, wt(q+M), wt L, wt(q+L)) |
  |---:|---|
  | 992 | (496, 0, 496, 0), (496, 0, 496, 512), (496, 0, 528, 512), (496, 0, 528, 1024) |
  | 1056 | (528, 0, 496, 512), (528, 0, 496, 1024), (528, 0, 528, 0), (528, 0, 528, 512) |

* **Rows kept.** A new tree uses the rows of the old case I trees: the rows of [r10lp.md](r10lp.md), the row 'Anon', and the Dickson boxes of the eight words ζ+ρ of top11_rows.md. The checker takes all of them from check_top11_gap.py.
* **Rows added.** Two families, both valid in case I of (5,0) at e=0 only: the 16-digit rows and the ζ-level rows below. A tree may also split the two 16-digit boxes, and it may close a box that no pair of forms realizes.
* **Rows not touched.** The record leaves, the case II leaves, and the plain leaves are those of top11_gap.json. Their largest bounds stay 810.71 and 824.46 (record), and 822.57 and 868.71 (case II).

The new rows do not depend on the level gap. If the gap rises, as is being tried in parallel, only the row 'Anon' changes, and the generator reads it from top11_gap_gen.py. The sensitivity table at the end shows what to expect.

## The 16-digit lemma

On the X side let S=X₀+X₁, and on the Z side S=Z₀+Z₁, as functions of the ten core bits. Let s₁₆=⌊S/16⌋ mod 2.

**Lemma 1 (proved).** In case I of the cell (5,0) with e=0, the word s₁₆ has degree at most four on each side. So its weight is 0, 1024, or in [64,960].

*Proof.* (a) *Digits.* On the X side, f and g are defined by x≡2q+4f and y≡2q+4g modulo eight, and u by x−y≡4m+8u modulo sixteen, where (x,y)=(X₀,X₁) and m=f+g. So x+y=(x−y)+2y≡4m+8u+4q+8g. Since 4m+4q=4(m⊕q)+8mq and u+g+mq=ζ+m,

    S ≡ 4(m⊕q) + 8(ζ⊕m)   (mod 16)   on the X side.

On the Z side x=ra and y=rb with r=(−1)^q, a≡1+4f, b≡1+4g modulo eight, and again x−y≡4m+8u modulo sixteen. Then 2y≡2+4q+8q+8g, and the same steps give

    S ≡ 2 + 4(m⊕q) + 8(ζ⊕m⊕q)   (mod 16)   on the Z side.

The checker verifies both formulas on all 343 local states.

(b) *Degrees of the digits.* Since P=Q, the words m+q are affine on both sides (M+q and L+q have zero polar). In case I, ζ is quadratic. So S≡2ε+4λ+8ρ modulo sixteen, with ε constant, λ affine, and ρ quadratic.

(c) *Lift.* Expand integer functions on the ten bits as Σ_I c_I x^I over the integers, the numerical normal form. By r10pairs.md, section "Two Parseval equations", the normalized Fourier coefficients of S are in {0,±1}. So S=Σ_b h(b)(−1)^{b·x} with h integer, and (−1)^{b·x}=Π_{i∈b}(1−2x_i) gives c_I(S)=(−2)^{|I|}Σ_{b⊇I}h(b). Hence 2^{|I|} divides c_I(S). For a Boolean word of degree d, c_J is divisible by 2^{⌈|J|/d⌉−1}. Indeed a sum modulo two of monomials t_1,…,t_k equals Σ_{∅≠U}(−2)^{|U|−1}Π_{i∈U}t_i over the integers, and a product of |U| monomials of degree at most d has degree at most d|U|. Now put G=S−2ε−4λ−8ρ. By (a) G=16H with H integer, and H=⌊S/16⌋ since 0≤2ε+4λ+8ρ≤14. For |I|≥5, 32 divides c_I(S), 2^{|I|+1} divides 4c_I(λ), and 2^{2+⌈|I|/2⌉} divides 8c_I(ρ). So 32 divides c_I(G)=16c_I(H), and c_I(H) is even. Reducing modulo two, the algebraic normal form of s₁₆=H mod 2 has no monomial of degree five or more. The weights follow from the minimum distance 64 of RM(4,10). ∎

**Rows.** For each side, the number of positions with s₁₆=1 lies in a box, either [0,1024], {0}, [64,1024], [64,960], {1024}, or [0,960]. A tree splits a box only at the gaps (0,64) and (960,1024). A leaf carries the upper row 's16hi' and the lower row 's16lo' of its box. The local label ⌊(x+y)/16⌋ mod 2 is a function of the state, so these are rows in the sense of r10pairs.md.

The same argument one digit lower is the proof in r10pairs.md that u is quartic. The new input is that λ is affine when P=Q, and that ρ is quadratic in case I. Without these the lift gives only degree at most max(4, 3 deg λ, 2 deg ρ). In random samples s₁₆ indeed reaches degree eight.

## The ζ-level rows

**Lemma 2 (proved).** Take case I of the cell (5,0), a side, and R the polar of ζ on that side. Let (i′,j′)=(rank R/2, rank(R+Q)/2) be the class of the pair (Q,R). Let w=H+b_q q+b_m m+c with H one of f, u, f+qm, u+qm and binary b_q, b_m, c. Let E be one of

* a level of ζ or of ζ+q+m (k=2),
* a level of ζ+q or of ζ+m (k=3),
* a cell {q=b₁, ζ=b₂} or {m=b₁, ζ=b₂} (k=4).

Then the number of positions of the side in E with w=1 is at least FL[(i′,j′)][1,k], the floor of r10lp_check.floors() for the type h=1.

*Proof.* By r10pairs.md, section "Weight constraints", w has fourth part h₀Γ(Q)+h₁Γ(P)+h₂QP, and with P=Q the four choices of H give Γ(Q). The word ζ+q+m has polar R, since q+m is affine. The words ζ+q and ζ+m have polar R+Q, since P=Q. A cell has top QR, since PR=QR. So w·1_E has top Γ(Q)R, Γ(Q)(R+Q), or Γ(Q)QR for k=2, 3, 4. The routine floors() of r10lp_check.py evaluates the support estimate of r10pairs.md on exactly these tops, with the second form of the pair in the normal form p, and takes the least value over the normal forms of the class. For k=2 and 3 it also uses twice the cell floor, since each level is the union of two cells of the same top. In r10lp.md the second form is P. Here it is R. By the simultaneous normal form cited in r10pairs.md, every pair (Q,R) with Q nonsingular is equivalent to (Q₀,p) for one of the 512 forms p. So the floor is valid for R. ∎

Unlike the rows of top11_rows.md, these rows use the simultaneous normal forms in a non-vacuous way, since R is arbitrary.

**Which class.** The class of (Q,R) is not known. A leaf uses the least floor over the classes that its Dickson boxes allow. Every pair (q,ζ) of quadratic words with wt q=n maps, by an invertible affine change of the ten bits, to (q₀+c,ζ₀+ℓ+c′), where q₀ is the form Q₀ of check_r10pairs.py, c=0 for n=496 and c=1 for n=528, ζ₀ has polar one of the 512 normal forms, and ℓ is linear. So enumerating the 512 forms and the 2048 affine shifts lists every class at every pair of weights (wt ζ, wt(ζ+q)). There are 93 such pairs at each n. The checker recomputes the table by two Walsh transforms per form and tests it on 300 random quadratic pairs. On a side, the boxes of ζ and ζ+q give one set of classes. The boxes of ζ+q+m and ζ+m give another, since ζ+q+m has the same polar as ζ. The class lies in both. If the intersection is empty, the box holds no function, and the tree closes it with an empty leaf.

For example, at t=1056 the weights wt ζ=256 and wt(ζ+q)∈{512,544} force the class (1,4), with floors 46, 40, and 10 for k=2, 3, 4. The weights 256 and 496 or 528 force (1,5), with floors 32, 66, and 4.

## Certificates

The file [top11_rigid.json](top11_rigid.json) holds, for each t, the target, the level-gap constants of top11_gap.json, and one tree for each non-record weight leaf, keyed by its weight assignment. A node splits one of the eight Dickson boxes at two consecutive Dickson weights, or a 16-digit box at a gap. A leaf is an empty leaf or a certificate in the format of top11_gap.json. A ζ-level row carries its floor in its tag, and the checker asserts that the floor is at most the least floor of the classes allowed at that leaf.

| t | Trees | Leaves | Empty leaves | ζ-level rows used | 16-digit rows used | Largest case I leaf | Bound on w | top11_gap.md |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 992 | 4 | 18 | 6 | 2 | 4 | 847.27 | **844** | 848 |
| 1056 | 4 | 62 | 13 | 17 | 35 | 891.57 | **888** | 896 |

At t=992 the 16-digit rows do the work. The largest leaves have M=q, ζ_Z=0, and s₁₆=0 on the X side. At t=1056 both families are needed. The 16-digit rows alone give 893.33, and the ζ-level rows alone give 894.0, in floating point. The largest leaf there has M=q, wt(ζ_Z+q)=384, and s₁₆=0 on the X side.

## Checks and commands

* `python3 top11_rigid_gen.py` writes top11_rigid.json in about ten seconds. It needs highspy, as r10lp_gen.py. Floating point only finds the certificates.
* `python3 check_top11_rigid.py` verifies, in exact arithmetic and with the standard library, all leaves of top11_gap.json with the new trees in place. It imports coef and check_leaf from check_top11_gap.py, so the rows of top11_gap.md are not copied. It pins the 343 states, the 16-digit formulas, the level sets, and the word types. It recomputes the class table and counts that each tree partitions D13⁸ times the three 16-digit atoms. It then runs fourteen negative controls, each rejected: a ζ-level floor raised by two, a ζ-level row on f+u, the class table of the other weight of q, a live box declared empty, a 16-digit split at (0,128), a leaf without its 16-digit rows, a tree replaced by its first leaf, a split that skips a Dickson weight (two ways), a missing tree, a target lowered by four, the cell (4,1), the X formula used on the Z side, and a file with one entry. Time five seconds.
* `python3 check_top11_rigid_lemma.py 2027 12` tests Lemma 1 on random functions, with the sampler of check_top11_lemmas.py. It checks the digit formulas at every point, the divisibility of c_I(S), and the identity behind the lift in its general form, c_I(H) ≡ c_I(λ)/4 + c_I(ρ)/2 modulo two for |I|≥5. Random samples are not in case I, so this tests the mechanism, not the hypotheses. Its controls, each seen: without the ρ term the identity fails, s₁₆ has degree above four, and the X formula fails on the Z side. Time one second.
* `verify_top11_rigid.sh` runs both checks. The transcript is [top11_rigid_checks.txt](top11_rigid_checks.txt).

## Dependencies

* Theorem 1 of top11_gap.md and its certificate, refereed: all leaves except the case I trees of the non-record leaves, and the level gap behind the row 'Anon'.
* Lemmas A and B and the case split of top11_rows.md, refereed.
* The normalized Fourier coefficients of X₀+X₁ and Z₀+Z₁ in {0,±1}, from r10pairs.md.
* The fourth parts of f, u, and qm, the support estimate, and the simultaneous normal forms, from r10pairs.md and [r10lp.md](r10lp.md). The floors are those of r10lp_check.floors(), unchanged.

## Sensitivity to a larger level gap (scratch, floating point)

The case I optimum of the non-record leaves, with the 'Anon' limit h′ raised, before and after the new rows. Not certified. The record leaves would have to be redone with the new records.

| t | h′ | top11_gap.md rows | With the new rows |
|---:|---:|---:|---:|
| 992 | 90 | 848.36 | 846.91 |
| 992 | 94 | 843.27 | 841.82 |
| 992 | 98 | 838.18 | 836.73 |
| 1056 | 86 | 896.67 | 890.67 |
| 1056 | 90 | 886.05 | 879.0 |
| 1056 | 94 | 876.0 | 870.6 |

So a gap to h=90 at t=992 and h=86 at t=1056 would give about 840 and 876 with both ingredients, if the record leaves stay below. A dry run of top11_rigid_gen.py with 'Anon' at 94 and 90 found exact case I trees for 840 and 876, with largest leaves 843.27 and 879.83. They are not stored, since the record leaves of that setting do not exist yet. To merge, change GAP in top11_gap_gen.py and check_top11_gap.py, regenerate top11_gap.json, set TARGET in top11_rigid_gen.py and check_top11_rigid.py, and rerun the generator. The checker takes the row 'Anon' and its limit from check_top11_gap.py.

## Outlook (scratch)

* **Other cells.** The lift in Lemma 1 needs only that 4c_I(λ) and 8c_I(ρ) are divisible by 32 for |I|≥5. A quadratic λ of half-rank r has 2^{r+1}λ equal to the transform of an integer function, so 4c_I(λ) is divisible by 2^{|I|+1−r}. So the lemma holds whenever m+q has half-rank at most one and ζ is quadratic. This includes a side with quadratic ζ in the cells (4,1) and (5,1), where ζ is cubic by Lemma A. Not tried yet.
* **The quartic part of s₁₆.** The lift also gives the fourth part: Θ+Γ(R+Q) on the X side and Θ+Γ(R) on the Z side, with Θ common to both sides. Splitting on whether s₁₆ is cubic gave nothing in floating point.
* **The 32-digit.** When S≡0 modulo 32 on a side, the same lift gives ⌊S/32⌋ mod 2 of degree at most five. No gain found in floating point.
* **Sign rows for ζ.** The rows Σ D(−1)^R≤1024·2^k and 2^k Σ D(−1)^R≤Σ D² of r10pairs.md also hold for R=ζ+ρ in case I, with k read from the class table. In floating point they lower the two leaves of t=1056 with wt L=528 from 890.67 to 882.20, but the two with wt L=496 stay at 888.00. So the bounds do not move. With 'Anon' at 94 and 90 they give 841.82 and 876.49, again no better after rounding.
* **Combined zero character.** For each sign s, exactly one of X₀+sX₁ and Z₀+sZ₁ has a nonzero coefficient at the zero character (r10pairs.md), so |Σ_X(x+sy)|+|Σ_Z(x+sy)|=1024. These four rows per sign are valid and are not in r10lp.md. In floating point they change nothing, in these trees or in the plain programs of (5,0), (4,1), (5,1), (3,2), and (5,2), even when branching on which side carries the coefficient.
* **Extra cells.** The cells {q=b₁, ζ+m=b₂} and {m=b₁, ζ+q=b₂} have the same top QR. They change nothing in floating point.
