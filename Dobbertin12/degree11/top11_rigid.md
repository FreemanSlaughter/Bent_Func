# The rigid case I of the cell (5,0): the 16-digit and the levels of ζ

**Confirmed by a referee**, see [reviews.md](reviews.md), section "The rigid case I of the cell (5,0)". The repairs asked in the review are made. They change neither the certificate nor the bounds. Lemma 3 writes out an observation of the referee on the class table. Proved here, with exact certificates: in the cell (5,0), w≤844 at t=992 and w≤888 at t=1056. Scratch: the sensitivity table and the outlook at the end.

## Result

Use the [rank-ten normalization](allranks.md), the notation of [r10pairs.md](r10pairs.md), the cubic split of [top11_rows.md](top11_rows.md), and the level-gap split of [top11_gap.md](top11_gap.md). So e=0, T=q on ten core bits, n=wt q, F=A+zM, J=B+zL, P is the common polar of M and L, and ζ=f+u+qm on each side.

**Theorem (computer-verified).** In the cell (i,j)=(5,0) we have w≤844 at t=992 and w≤888 at t=1056.

The previous bounds were 848 and 896, by Theorem 1 of top11_gap.md. The new bounds are equal to the confirmed bounds of Theorem 2 of top11_gap.md for the cell (4,1). The bounds of all cells are collected in [top11_table.md](top11_table.md).

## What changes, for merging

The certificate is top11_gap.json with one part replaced. Everything else is reused and checked again.

* **Leaf.** Only the case I trees of the non-record leaves change. A non-record leaf has the row 'Anon', Σ_{X, q=0} f≥90 at t=992 and ≥86 at t=1056. There are four such weight leaves at each t, all with wt(q+M)=0, that is M=q.

  | t | Non-record weight leaves (wt M, wt(q+M), wt L, wt(q+L)) |
  |---:|---|
  | 992 | (496, 0, 496, 0), (496, 0, 496, 512), (496, 0, 528, 512), (496, 0, 528, 1024) |
  | 1056 | (528, 0, 496, 512), (528, 0, 496, 1024), (528, 0, 528, 0), (528, 0, 528, 512) |

* **Rows kept.** A new tree uses the rows of the old case I trees: the rows of [r10lp.md](r10lp.md), the row 'Anon', and the Dickson boxes of the eight words ζ+ρ of top11_rows.md. The checker takes all of them from check_top11_gap.py.
* **Rows added.** Two families, both valid in case I of (5,0) at e=0 only: the 16-digit rows and the ζ-level rows below. A tree may also split the two 16-digit boxes, and it may close a box that no pair (q,ζ) realizes, by Lemma 3.
* **Rows not touched.** The record leaves, the case II leaves, and the plain leaves are those of top11_gap.json. Their largest bounds stay 810.71 and 824.46 (record), and 822.57 and 868.71 (case II).

The new rows do not depend on the level gap. If the gap rises, only the row 'Anon' changes, and the generator reads it from top11_gap_gen.py. The sensitivity table at the end shows what to expect.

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

**Rows.** For each side, the number of positions with s₁₆=1 lies in a box, either [0,1024], {0}, [64,1024], [64,960], {1024}, or [0,960]. A tree splits a box only at the gaps (0,64) and (960,1024). The checker derives them from the degree bound, as 64=2^{10−4}. A leaf carries the upper row 's16hi' and the lower row 's16lo' of its box. The local label ⌊(x+y)/16⌋ mod 2 is a function of the state, so these are rows in the sense of r10pairs.md.

The same argument one digit lower is the proof in r10pairs.md that u is quartic. The new input is that λ is affine when P=Q, and that ρ is quadratic in case I. Without these the lift gives only degree at most max(4, 3 deg λ, 2 deg ρ). In random samples s₁₆ indeed reaches degree eight.

## The ζ-level rows

**Lemma 2 (proved).** Take case I of the cell (5,0), a side, and R the polar of ζ on that side. Let (i′,j′)=(rank R/2, rank(R+Q)/2) be the class of the pair (Q,R). Let w=H+b_q q+b_m m+c with H one of f, u, f+qm, u+qm and binary b_q, b_m, c. Let E be one of

* a level of ζ or of ζ+q+m (k=2),
* a level of ζ+q or of ζ+m (k=3),
* a cell {q=b₁, ζ=b₂} or {m=b₁, ζ=b₂} (k=4).

Then the number of positions of the side in E with w=1 is at least FL[(i′,j′)][1,k], the floor of r10lp_check.floors() for the type h=1.

*Proof.* By r10pairs.md, section "Weight constraints", w has fourth part h₀Γ(Q)+h₁Γ(P)+h₂QP, and with P=Q the four choices of H give Γ(Q). The word ζ+q+m has polar R, since q+m is affine. The words ζ+q and ζ+m have polar R+Q, since P=Q. A cell has top QR, since PR=QR. So w·1_E has top Γ(Q)R, Γ(Q)(R+Q), or Γ(Q)QR for k=2, 3, 4. The routine floors() of r10lp_check.py evaluates the support estimate of r10pairs.md on exactly these tops, with the second form of the pair in the normal form p, and takes the least value over the normal forms of the class. In r10lp.md the second form is P. Here it is R. By the simultaneous normal form of [twisted8.md](twisted8.md), paragraph "Normal form", every pair (Q,R) with Q nonsingular is equivalent to (Q₀,p) for one of the 512 forms p. That proof is written for eight bits, but it does not use the dimension. The referee checked it line by line. So the floor is valid for R.

For k=2 and 3, floors() also raises the level floor to twice the cell floor. This is valid, since each level is the union of two cells of top QR. A level of ζ or of ζ+q is the union of two cells {q=b₁, ζ=b₂}, and a level of ζ+m of two cells {m=b₁, ζ=b₂}. A level of ζ+q+m is {q=0, ζ+m=b}∪{q=1, ζ+m=b+1}, and a cell {q=b₁, ζ+m=b₂} has top Q(R+Q), which is also QR since Q∧Q=0. In any case the doubling never binds here: in all 21 classes the floors of type h=1 for k=2 and 3 equal the support estimates of the levels themselves, which the checker recomputes. ∎

Unlike the rows of top11_rows.md, the floors of these rows use the simultaneous normal forms in a non-vacuous way, since R is arbitrary. The class sets do not, by Lemma 3 below.

**Which class.** The class of (Q,R) is not known. A leaf uses the least floor over the classes that its Dickson boxes allow. These come from the following lemma. Part (c) was found by the referee.

**Lemma 3 (proved).** Let q be a quadratic word on the ten bits with nonsingular polar Q and weight n, and let ζ be a quadratic word whose polar R has class (i′,j′). Then

* (a) wt ζ is 512±2^{9−i′}, or 512 when i′≤4, and wt(ζ+q) is 512±2^{9−j′}, or 512 when j′≤4,
* (b) i′+j′≥5,
* (c) if i′+j′=5 and neither weight is 512, then (512−wt ζ)(512−wt(ζ+q)) has the sign of 512−n.

*Proof.* (a) is Dickson's theorem. After an affine change of the bits, a quadratic word whose polar has half-rank k is x₁x₂+…+x_{2k−1}x_{2k} plus an affine word in the other 10−2k bits. Its weight is 512 when that affine word is not constant, and 512±2^{9−k} otherwise. (b) holds since Q=R+(R+Q) has rank ten. (c) Let V₁=rad R and V₂=rad(R+Q). Their intersection lies in rad Q=0, and their dimensions 2j′ and 2i′ add up to ten, so V=V₁⊕V₂. For v₁∈V₁ and v₂∈V₂ we have R(v₁,v₂)=0 and (R+Q)(v₁,v₂)=0, so V₁ and V₂ are Q-orthogonal. Also ζ(v₁+v₂)=ζ(v₁)+ζ(v₂)+ζ(0), and ζ is affine on V₁. If ζ is not constant on V₁, it is balanced. So wt ζ≠512 gives ζ(v₁+v₂)=ζ(v₂). In the same way wt(ζ+q)≠512 gives (ζ+q)(v₁+v₂)=(ζ+q)(v₁). Then q(v₁+v₂)=ζ(v₂)+(ζ+q)(v₁). Write Σ_φ=Σ_x(−1)^{φ(x)}=1024−2 wt φ. Then

    Σ_ζ · Σ_{ζ+q} = |V₁| Σ_{v₂}(−1)^{ζ(v₂)} · |V₂| Σ_{v₁}(−1)^{(ζ+q)(v₁)} = 1024 Σ_q,

that is, (512−wt ζ)(512−wt(ζ+q))=512(512−n). ∎

Part (c) is the relation Arf(ζ)+Arf(ζ+q)=Arf(q) on this Q-orthogonal splitting. At n=496 the two weights lie on the same side of 512, and at n=528 on opposite sides.

The checker computes the table of Lemma 3, from the weight pairs (wt ζ, wt(ζ+q)) to classes, at n=496 and n=528. It also computes the table of the pairs (q₀+c, ζ₀+ℓ+c′), where q₀ is the word with polar Q₀ of check_r10pairs.py, c=0 for n=496 and c=1 for n=528, ζ₀ is the word of one of the 512 normal forms, and ℓ+c′ runs over the 2048 affine words. Each of these pairs occurs, so this table lies inside the true table, of the classes of all pairs (q,ζ) with wt q=n. That lies inside the table of Lemma 3. The checker finds the two computed tables equal, with 93 weight pairs at each n. So all three are equal. The class sets, and hence the empty leaves, rest on Lemma 3 and not on the normal form theorem. Without (c) the table would have 12 more weight pairs at each n, all with i′+j′=5 and neither weight 512. The checker also tests the table on 300 random quadratic pairs.

On a side, the boxes of ζ and ζ+q give one set of classes. The boxes of ζ+q+m and ζ+m give another, since ζ+q+m has the same polar as ζ, and (ζ+q+m)+q=ζ+m. The class lies in both. If the intersection is empty, the box holds no function, and the tree closes it with an empty leaf. There are 19 empty leaves, 6 at t=992 and 13 at t=1056. Part (c) is needed only at t=1056, in 5 empty leaves and in 1 leaf with a ζ-level row. Everywhere else (a) and (b) alone would do. The checker reports these counts.

**Where the normal forms enter.** In each of the 15 leaves with ζ-level rows (1 at t=992 and 14 at t=1056, with 19 rows), the floor of each row is the least floor of its box. It is attained at a class that is a single orbit of pairs (Q,R): (1,4), (1,5), (2,3), (3,2), or (4,1). In the classes (1,4) and (1,5), R=α∧β with α=Q(a,·) and β=Q(b,·) for independent a and b, and R+Q is singular exactly when Q(a,b)=1. So the class fixes Q(a,b), and by Witt's theorem the symplectic group of Q moves any such pair (a,b) to any other. The class (4,1) is (1,4) with R and R+Q exchanged. When i′+j′=5, the proof of Lemma 3 shows that V is the Q-orthogonal sum of rad R and rad(R+Q), with R=0 on the first and R=Q on the second, and any two such splittings with the same dimensions are related by the symplectic group. So for these classes the floor holds for every pair of the class, without the normal form theorem. The other classes allowed in these boxes, such as (2,4), (4,2), and (5,2), and up to 14 other classes in the X-side leaves with the floor 40, have floors at least as large. Those floors are minima over the normal forms, so they use twisted8.md.

For example, at t=1056 the weights wt ζ=256 and wt(ζ+q)∈{512,544} force the class (1,4), with floors 46, 40, and 10 for k=2, 3, 4. The weights 256 and 496 or 528 force (1,5), with floors 32, 66, and 4.

## Certificates

The file [top11_rigid.json](top11_rigid.json) holds, for each t, the target, the level-gap constants of top11_gap.json, and one tree for each non-record weight leaf, keyed by its weight assignment. A node splits one of the eight Dickson boxes at two consecutive Dickson weights, or a 16-digit box at a gap. A leaf is an empty leaf or a certificate in the format of top11_gap.json. A ζ-level row carries its floor in its tag, and the checker asserts that the floor is at most the least floor of the classes allowed at that leaf.

| t | Trees | Leaves | Empty leaves | ζ-level rows used | 16-digit rows used | Largest case I leaf | Bound on w | top11_gap.md |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 992 | 4 | 18 | 6 | 2 | 4 | 847.27 | **844** | 848 |
| 1056 | 4 | 62 | 13 | 17 | 35 | 891.57 | **888** | 896 |

At t=992 the 16-digit rows do the work. The largest leaves have M=q, ζ_Z=0, and s₁₆=0 on the X side. At t=1056 both families are needed. The 16-digit rows alone give 893.33, and the ζ-level rows alone give 894.0, in floating point. The largest leaf there has M=q, wt(ζ_Z+q)=384, and s₁₆=0 on the X side.

## Checks and commands

* `python3 top11_rigid_gen.py` writes top11_rigid.json in about ten seconds. It needs highspy, as r10lp_gen.py. Floating point only finds the certificates. The generator imports the constants and the local labels from check_top11_rigid.py, so they are typed once. After the repairs it still writes the same file, byte for byte.
* `python3 check_top11_rigid.py` verifies, in exact arithmetic and with the standard library, all leaves of top11_gap.json with the new trees in place. It imports coef and check_leaf from check_top11_gap.py, so the rows of top11_gap.md are not copied. It pins the 343 states, the 16-digit formulas, the level sets, and the word types. It derives the 16-digit gaps from the degree bound of Lemma 1. It recomputes the class table from the normal forms and checks that it equals the table of Lemma 3, and it checks that the doubling in floors() never binds for the ζ-level floors. It counts that each tree partitions D13⁸ times the three 16-digit atoms, which repeats what the assertions on each split already force, as a second check. It reports where part (c) of Lemma 3 is needed and at which classes the ζ-level floors are attained. It then runs eighteen negative controls. Each must be rejected by the assertion it targets, and the script stops if a control is accepted, is rejected for another reason, or finds nothing to change. The controls are a ζ-level floor raised by two in a box with one class, an X-side floor 40 of a level of ζ+q raised to 42 in a box with 15 classes whose floors range from 40 to 66, a ζ-level row on f+u, the class table of the other weight of q, a live box declared empty, a 16-digit split at (0,128), a leaf without its 16-digit rows, a leaf, a tree, and a certificate entry each with an extra key, a tree replaced by its first leaf, a split that skips a Dickson weight (two ways), a missing tree, a target lowered by four, the cell (4,1), the X formula used on the Z side, and a file with one entry. The second control pins the minimum over the classes: with the maximum in its place, the script accepts that control and stops. Time about six seconds.
* `python3 check_top11_rigid_lemma.py 2027 12` tests Lemma 1 on random functions, with the sampler of check_top11_lemmas.py. It checks the digit formulas at every point, the divisibility of c_I(S), and the identity behind the lift in its general form, c_I(H) ≡ c_I(λ)/4 + c_I(ρ)/2 modulo two for |I|≥5. Random samples are not in case I, so this tests the mechanism, not the hypotheses. Its controls, each seen: without the ρ term the identity fails, s₁₆ has degree above four, and the X formula fails on the Z side. Time one second.
* `verify_top11_rigid.sh` runs both checks. The transcript is [top11_rigid_checks.txt](top11_rigid_checks.txt).

## Dependencies

* Theorem 1 of top11_gap.md and its certificate, refereed: all leaves except the case I trees of the non-record leaves, and the level gap behind the row 'Anon'.
* Lemmas A and B and the case split of top11_rows.md, refereed.
* The normalized Fourier coefficients of X₀+X₁ and Z₀+Z₁ in {0,±1}, from r10pairs.md.
* Dickson's theorem on quadratic words, for Lemma 3.
* The fourth parts of f, u, and qm, and the support estimate, from r10pairs.md and [r10lp.md](r10lp.md). The floors are those of r10lp_check.floors(), unchanged.
* The simultaneous normal form of [twisted8.md](twisted8.md), paragraph "Normal form", for the floors of the ζ-level rows only. Its proof is written for eight bits but does not use the dimension, and the referee checked it line by line. The class sets and the empty leaves do not depend on it.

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

So a gap to h=90 at t=992 and h=86 at t=1056 would give about 840 and 876 with both ingredients, if the record leaves stay below. A dry run of top11_rigid_gen.py with 'Anon' at 94 and 90 found exact case I trees for 840 and 876, with largest leaves 843.27 and 879.83. They are not stored, since the record leaves of that setting do not exist yet. To merge, change GAP in top11_gap_gen.py and check_top11_gap.py, regenerate top11_gap.json, set TARGET in check_top11_rigid.py, which the generator imports, and rerun the generator. The checker takes the row 'Anon' and its limit from check_top11_gap.py.

## Outlook (scratch)

* **Other cells.** The lift in Lemma 1 needs only that 4c_I(λ) and 8c_I(ρ) are divisible by 32 for |I|≥5. A quadratic λ of half-rank r has 2^{r+1}λ equal to the transform of an integer function, so 4c_I(λ) is divisible by 2^{|I|+1−r}. So the lemma holds whenever m+q has half-rank at most one and ζ is quadratic. This includes a side with quadratic ζ in the cells (4,1) and (5,1), where ζ is cubic by Lemma A. Not tried yet.
* **The quartic part of s₁₆.** The lift also gives the fourth part: Θ+Γ(R+Q) on the X side and Θ+Γ(R) on the Z side, with Θ common to both sides. Splitting on whether s₁₆ is cubic gave nothing in floating point.
* **The 32-digit.** When S≡0 modulo 32 on a side, the same lift gives ⌊S/32⌋ mod 2 of degree at most five. No gain found in floating point.
* **Sign rows for ζ.** The rows Σ D(−1)^R≤1024·2^k and 2^k Σ D(−1)^R≤Σ D² of r10pairs.md also hold for R=ζ+ρ in case I, with k read from the class table. In floating point they lower the two leaves of t=1056 with wt L=528 from 890.67 to 882.20, but the two with wt L=496 stay at 888.00. So the bounds do not move. With 'Anon' at 94 and 90 they give 841.82 and 876.49, again no better after rounding.
* **Combined zero character.** For each sign s, exactly one of X₀+sX₁ and Z₀+sZ₁ has a nonzero coefficient at the zero character (r10pairs.md), so |Σ_X(x+sy)|+|Σ_Z(x+sy)|=1024. These four rows per sign are valid and are not in r10lp.md. In floating point they change nothing, in these trees or in the plain programs of (5,0), (4,1), (5,1), (3,2), and (5,2), even when branching on which side carries the coefficient.
* **Extra cells.** The cells {q=b₁, ζ+m=b₂} and {m=b₁, ζ+q=b₂} have the same top QR. They change nothing in floating point.
