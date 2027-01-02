# A level gap for the varying radical: the cells (5,0) and (4,1)

**Work in progress.** Theorems 1 and 2 have been refereed and confirmed, see [reviews.md](reviews.md). Theorem 3 is new and not refereed. Proved here, with exact certificates: in the cell (5,0), w≤848 at t=992 and w≤896 at t=1056, using the cubic split of [top11_rows.md](top11_rows.md), which is confirmed. In the cell (4,1), w≤844 at t=992 and w≤888 at t=1056 (Theorem 2), and w≤832 and w≤872 (Theorem 3), with no unrefereed input beyond this note. Heuristic, not proved: the paragraph "What grows with w" and the direct count after the table of records. Scratch: the outlook at the end.

## Result

Use the [rank-ten normalization](allranks.md) and the notation of [r10pairs.md](r10pairs.md): e=0, T=q on ten core bits, n=wt q, F=A+zM, J=B+zL, P the common polar of M and L, i=rank(P)/2, j=rank(P+Q)/2.

**Theorem 1 (computer-verified).** In the cell (i,j)=(5,0) we have w≤848 at t=992 and w≤896 at t=1056.

**Theorem 2 (computer-verified).** In the cell (i,j)=(4,1) we have w≤844 at t=992 and w≤888 at t=1056.

**Theorem 3 (computer-verified, not refereed).** In the cell (i,j)=(4,1) we have w≤832 at t=992 and w≤872 at t=1056.

The previous bounds were 948 and 984 for (5,0) and 872 and 912 for (4,1) in [r10lp.md](r10lp.md), and 896 and 944 for (5,0) in [top11_rows.md](top11_rows.md). Since then [top11_rigid.md](top11_rigid.md), confirmed by a referee, has lowered (5,0) to 844 and 888. With it and the three theorems, the largest entries of the [current table](top11_table.md) are

| t | Largest cells |
|---:|---|
| 992 | (5,0) 844, (4,1) 832, (5,1) 828, (3,2) 808 |
| 1056 | (5,0) 888, (4,1) 872, (5,1) 872, (3,2) 844 |

So the column maxima are **844 at t=992 and 888 at t=1056**. Without Theorem 3 they are reached in both (5,0) and (4,1), with it in (5,0) alone, and the next cells are (4,1) and (5,1). The column t=1024 is unchanged at 800.

All three arguments follow [fixedrad_end.md](fixedrad_end.md): a refereed enumeration of light sections, and a test that every light configuration fails. In (5,0) the sections live on a ten-bit level, in (4,1) on eight-bit fibres. The test is new. It uses the odd quarter of X, which the fixed radical never needed.

## Answers to the three questions

**What replaces the core and its coset.** In general the X side carries the pair (T′,K″) with T′=q+M and K″=F₀+u+qM+q, where u=(X₀−X₁−4M)/8 mod 2. By Lemma A of top11_rows.md the fourth part of K″ is Γ(P+Q), the divided square of the polar of T′. For j=5 this is the level problem of fixedrad_end.md verbatim. For j≤1 it degenerates, since K″ is cubic. In the cell (5,0) the budget forces M=q at large w, so T′=0. Then the relevant level object is the pair (q,A) with A=F₀. **A lies in the coset of B modulo quadratics**, because F+J is quadratic. So the ten-bit core B and its coset survive unchanged, and the level is q=0, of 1024−n points.

**What grows with w (heuristic).** This paragraph explains the method. It is not proved here, and nothing below uses it. The allowance b=136n+63232−112w of [aff528.md](aff528.md) falls by 112 per unit of w, as in the fixed case. With M=q the inactive F ones should cost 224 each, and the active points cost nothing in the even quarter. They are charged in the odd quarter instead, see the local inequality below. So at large w the level weight h=wt(A on q=0) should be small. The proof replaces this count by the linear program.

**The light list.** The level-gap enumeration of fixedrad_end.md lists every (A,q) with h≤86 on a level of 528 points and every one with h≤82 on a level of 496 points. Its records are the light sections. There are three types, of classes 232, 260, and 272.3. None is excluded by an earlier note in the varying case: classes I and II at [584](vary584v.md) have the core of weight 232 and class III the core of weight 260. Here every record fails the active transform test, at every w above 810 and 824 respectively.

## The active transform test

Write O=(X₀−X₁)/2 on the ten core bits. By [r10pairs.md](r10pairs.md), section "Two Parseval equations", the normalized coefficients of X₀−X₁ lie in {0,±1}. So the unnormalized transform of O satisfies |Ô(b)|≤512 for every b.

Let W be the unnormalized transform of the active level signed by A, that is of q(−1)^A. Fourier inversion gives

    Σ_{q=1} (−1)^A O = 2⁻¹⁰ Σ_b Ô(b) W(b) ≤ L1/2,     L1 = Σ_b |W(b)|.                  (1)

This holds for every A and every M. It is useful only when L1 is small. Cauchy-Schwarz gives L1≤1024√n, and then (1) says nothing, since the left side is at most 18n.

**Local inequality (the reason (1) bites).** At an active point with M=1 the two F values differ, so (−1)^A X₀≡2 and (−1)^A X₁≡6 modulo eight. Enumerating the pairs with |Xᵢ|≤18, the local cost d(X₀)+d(X₁)+R²/4 of fixedrad_end.md, with R=(X₀+X₁)/2, is at least 8(18−(−1)^A O). Equality holds for (−1)^A O=18 and −14. So if M=q, the active level costs at least 144n−4L1 by (1), in the heuristic count below. The certificates do not use this inequality. They use (1) as a row, and the pointwise check covers all states.

**Records.** The program [top11_gap_l1.cpp](top11_gap_l1.cpp) reruns the records of fixedrad_end.md and computes L1 for each. L1 is an invariant of a record, since affine maps and the addition of T′ times an affine word only permute and negate W.

| Level points | h | Records | Class of the light word | Peak | L1 |
|---:|---:|---:|---|---:|---:|
| 528 | 66 | 264 | 232 | 164 | 11296 |
| 528 | 86 | 43578 | 260 | 148 | 13376 |
| 496 | 82 | 48779 | 272.3 | 148 | 13880 |

Each L1 is constant on its records. For class 232 the record is B₀=1+σ₃+σ₄ with q=σ₂, and then W depends only on the weight of the frequency: 164 at weights 0 and 10, −164 at 9, ±28 at weights 1, 2, 7, 8, and ±4 elsewhere. The checker recomputes this model directly.

**A heuristic count, not proved.** For comparison, 144n−4L1 is 26240 and 17920 at t=992 and 20512 at t=1056. Adding 224h for the level gives 41024, 37184, and 38880. If the allowance b and the cost 224 per inactive F one carried over from the fixed radical, this would give w≤800, 832, and 856 for the records before any linear program. We have not proved this, and the certificates do not use it. The checker prints these numbers with the label "heuristic".

## Proof of Theorem 1

The certificates follow [top11_rows.md](top11_rows.md). Its weight leaves fix some of the four quadratic weights wt M, wt(q+M), wt L, wt(q+L). A leaf is plain, with the rows of [r10lp.md](r10lp.md) only, or it is split by h=wt(A on q=0).

* **Record leaf,** h≤86 at t=992 and h≤82 at t=1056. Then (A,q) is equivalent to a record, so L1≤13376, respectively L1≤13880. The leaf adds the row (1) with this L1. Its local label is (−1)^f(x−y)/2 on X states with q=1, where f=A. The row Σ_{q=0} f≤h_rec is also valid there, and the checker allows it, but none of the eight record leaves uses it. So the record leaves use only the row (1).
* **Non-record leaf,** h≥90 at t=992 and h≥86 at t=1056. The level weight is 2 modulo four by the [weight congruence](genzero.md), as used in fixedrad_end.md, so these are the next admissible values. The leaf adds the row Σ_{q=0} f≥90, respectively ≥86, and then applies the cubic split of top11_rows.md: a case II leaf with its sixteen rows, and a case I tree over Dickson boxes.

The split leaves occur only where the plain bound is above the target. The largest bounds are

| t | Record leaves | Case II | Case I | Bound on w |
|---:|---:|---:|---:|---:|
| 992 | 810.71 | 822.57 | 848.36 | 848 |
| 1056 | 824.46 | 868.71 | 897.14 | 896 |

**Why the floor matters.** In the optimal solution of the program of r10lp.md at t=992 with M=q, the X side has exactly 66 inactive F ones on q=0, at the sextic floor 66, and the active level is free, with X₀=−X₁=±18. This is the shape of the 232 record. Raising only the row for A on q=0 from 66 to 90 moves the optimum of case I from 898.33 to 848.36. Adding the level-gap floors to the other coset words of the split changes nothing at t=992. So the record test and the single row for A do all the work.

## Dependencies of Theorem 1

* The level bound and the records of [fixedrad_end.md](fixedrad_end.md), refereed. Only the records of the enumeration are used, not the coset tests of fixedrad_uniform.md.
* The congruence h≡2 modulo four of [genzero.md](genzero.md), as used in fixedrad_end.md.
* Lemmas A and B and the case split of [top11_rows.md](top11_rows.md), confirmed by a referee, see [reviews.md](reviews.md). Without the split the non-record leaf gives only 908.71 at t=992.
* The rows of [r10lp.md](r10lp.md), with the simultaneous normal forms cited there.

## The cell (4,1)

Here P has rank eight and P+Q rank two. In r10lp.md the top of this cell has wt(q+M)=256. The other branches are small. With wt(q+M)=512 the plain program gives 654.25, 649.68, and 645.11 at t=992 and 697.68, 693.11, and 688.54 at t=1056, for wt M=480, 512, and 544 (values of the linear program). With wt(q+M)=768 it is infeasible. In the certificate the nodes wt M=480 and 512 at t=992 and wt M=512 and 544 at t=1056 are split by wt(q+M). There the branches wt(q+M)=512 are separate plain leaves, and wt(q+M)=768 is certified infeasible by four Farkas leaves. The nodes wt M=544 at t=992 and wt M=480 at t=1056 are single plain leaves for all wt(q+M), with bounds 839.11 and 891.68.

**Fibres.** A rank-two quadric of weight 256 is a product, q+M=ℓ₁ℓ₂ with independent affine forms. Let V be the common kernel of their linear parts. It is the radical of P+Q, of dimension eight. It meets R=rad P only in zero. Indeed for r in R we have Q(r,·)=(P+Q)(r,·)=ℓ₁(r)ℓ₂+ℓ₂(r)ℓ₁, which is nonzero for r≠0 because Q is nonsingular. So the ten-space is V⊕R, and P restricted to V is nonsingular. Write x=y+ar₁+br₂ with y in V. The four cosets of V are the *fibres*, labeled by (a,b). One of them is E={q+M=1}. On the other three, the *good* fibres, q=M.

On R the form M has zero polar, so M=m₈(y)+κ(a,b) with κ affine. Replacing m₈ by m₈+1 if needed, wt m₈=120. A fibre with κ=0 has 120 points with M=1, one with κ=1 has 136. The weights wt M and wt q=t/2 fix the pattern of κ.

| t | wt M | κ on the good fibres | κ on E | f on the cell (0,0), by configuration |
|---:|---:|---|---:|---|
| 992 | 480 | 0, 0, 0 | 0 | 30 (aligned), 42, 48, 54 |
| 992 | 512 | 0, 0, 1 | 1 | 40, 44, 52 |
| 1056 | 512 | 0, 1, 1 | 0 | 40, 50 |
| 1056 | 544 | 1, 1, 1 | 1 | 36 |

The other pairs (992,544) and (1056,480) admit no pattern. The certificate does not need this: their nodes are plain leaves, with bounds 839.11 and 891.68.

**Sections.** Q restricts to P₈=P|V on V and to a∧b on R, and V is orthogonal to R. So Γ(Q)=Γ(P₈)+q₈·ab up to terms of degree at most three, where q₈ is any quadratic with polar P₈. Hence every word of type f, u, f+qm, or u+qm, plus any affine word in q, m, and 1, restricts on each fibre to an eight-bit word with quartic part Γ(P₈). Its restrictions to two fibres differ by a quadratic word, since no monomial has three y bits and one label bit. The cells of (q,M) are unions of fibre levels: the cell (0,0) is the union of the levels M=0 of the good fibres, (1,1) of their levels M=1, and (1,0) and (0,1) are the two levels of E.

We use two facts about eight-bit sections, that is, restrictions to one level {q₈=c} of a word with quartic part Γ(P₈).

* **S1.** On a level of 136 points the least section weights are 10 and then 16. On a level of 120 points the least is 12. This is the support and lift step of fixedrad_end.md: its four consistent solutions of weight at most 14 have weights 10 on a level of 136 points and 12, 14, 14 on a level of 120 points. Weights are even by degree.
* **S2.** In the coset, modulo quadratics, of the section of weight 10, the only section of weight at most 20 on a level of 136 points is that section itself. Every section of that coset on a level of 120 points has weight at least 20. Both follow from the table below, computed by [top11_gap_fib.cpp](top11_gap_fib.cpp) with the polar scan of fixedrad_end.md and, for the first line, by the independent brute force [top11_gap_fib_brute.cpp](top11_gap_fib_brute.cpp) over all 2²⁷ quadratic parts modulo one pair product. By S1 and the lift, a word with a section of weight 10 is, after an affine symplectic change of the fibre coordinates, the first lift solution plus (q₈+c)λ with λ affine. On each level that extra term is affine, and the scan minimizes over all affine corrections. So S2 holds for every such word.

| Least section of the coset | Sections of weight ≤20 on 136 points | on 120 points |
|---|---|---|
| 10 on 136 points | 10 (itself, once) | 20 (126 times) |
| 12 on 120 points | 18 (3 times) | 12 (itself, once) |
| 14 on 120 points, first | 16 (once), 18 (twice) | 14 (itself, once) |
| 14 on 120 points, second | none | 14 (itself, once) |

Only the first line is used. S1 gives the *fibre rows*: each word above has weight at least the sum, over the fibre levels of a cell, of 10 per level of 136 points and 12 per level of 120 points.

**Configurations.** The good fibres lie in one coset. If one of them carries the section of weight 10, S2 bounds the other two. Otherwise S1 does. The last column of the table lists the resulting lower bounds for the weight G of f on the cell (0,0). Only one configuration at t=992 has G<40: with wt M=480, all three good fibres carry the section of weight 10. (At t=1056 the node wt M=544 has G≥36, and there the fibre rows alone suffice.) Then S2 forces the three fibres to carry the same section. So the restrictions of f to two of them differ by a quadratic that vanishes on the level of 136 points of m₈. Such a quadratic is 0 or m₈, since the quadratics vanishing on a level of m₈ form a space of dimension one. On the active levels, where m₈=1, the three restrictions therefore agree up to constants. In the canonical coordinates of S2 they are V₁ plus one affine word common to all fibres, up to constants, with V₁ the first lift solution. So their active transforms W agree up to sign, with one common shift.

**Alignment bites.** The row (1) restricted to the good fibres reads Σ_{q=M=1} (−1)^f O ≤ L1(ĝ)/2, where ĝ is the ten-bit transform of the good active points signed by f. It holds for every f. At a frequency (β,γ), with γ dual to the labels, ĝ=Σ (−1)^{γ·a} W_a(β) over the three good labels. When the three W_a agree up to sign, summing |ĝ| over γ gives 3+1+1+1 times |W|. So L1(ĝ)=6·1440=8640, where 1440 is the absolute sum of the active transform of the section of weight 10 (recomputed by the checker). Without alignment the bound would be 12·1440, which is useless.

**Leaves.** The exact bounds of the split leaves, at the weight nodes with wt(q+M)=256, are:

| t | wt M | Leaf | Bound |
|---:|---:|---|---:|
| 992 | 480 | fibre rows, G≥42 | 846.21 |
| 992 | 480 | fibre rows, aligned, row (1) with 8640 | 715.93 |
| 992 | 512 | fibre rows, G≥40 | 842.21 |
| 1056 | 512 | fibre rows, G≥40 | 889.07 |
| 1056 | 544 | fibre rows | 889.07 |

The plain leaves are lower, except the node wt M=480 at t=1056, a plain leaf with 891.68. So w≤844 at t=992 and w≤888 at t=1056.

**Dependencies of Theorem 2.** The inputs are the rows of r10lp.md, S1 (refereed with fixedrad_end.md), S2 (computed twice here), and the identity (1). Lemmas A and B of top11_rows.md are not used. The floors of the rows 'w' of r10lp.md are minima over the simultaneous normal forms of (Q,P) in the class (4,1), which r10lp.md cites from [twisted8.md](twisted8.md). Unlike in the cell (5,0), where P=Q, this dependence is not vacuous here. The binding plain leaf at t=1056 (wt M=480, 891.68) uses the floors 10, 40, and 120. In the split leaves every floor 'w' that is used is also implied by the fibre rows, so only the plain leaves depend on the normal forms.

## The cell (4,1), refined

Theorem 3 replaces S2 by lists of sections in all four cosets of S1, and the aligned leaf by a leaf that also covers two equal sections.

**S3.** Let V₁, V₂, V₃, V₄ be the four lift solutions of S1, with least sections 10 on 136 points and 12, 14, 14 on 120 points. For each j and each level of Q, S3 lists every section of weight at most 28 of the coset V_j+RM(2,8) on that level. [top11_gap_secscan.cpp](top11_gap_secscan.cpp) computes the lists with the polar scan of fixedrad_end.md, in three seconds. [top11_gap_secbrute.cpp](top11_gap_secbrute.cpp) computes them again by brute force over all 2²⁷ quadratic parts modulo Q and all 2⁸ linear parts, in nineteen minutes. The two lists are identical. They hold 10585 sections:

| Coset | Level of 136 points | Level of 120 points |
|---|---|---|
| V₁ | 10 (once), 24 (120), 26 (126) | 20 (126), 22 (120), 28 (3780) |
| V₂ | 18 (3), 28 (112) | 12 (once), 24 (144), 26 (432), 28 (1836) |
| V₃ | 16 (once), 18 (twice), 24 (9), 26 (30), 28 (110) | 14 (once), 22 (51), 24 (160), 26 (450), 28 (1468) |
| V₄ | 24 (10), 26 (12), 28 (10) | 14 (once), 22 (15), 26 (258), 28 (1196) |

Each coset has exactly one section of weight at most 14, its least one. Up to weight 20 the row of V₁ is S2. The next weight on 136 points is 24, as the referee of Theorem 2 found.

**Cosets of the good fibres.** The restrictions of f to the three good fibres lie in one coset modulo quadratics. Suppose that this coset has a section of weight at most 14, on either level. As in S2, an affine change of the fibre coordinates that takes m₈ to Q takes the three restrictions to V_j+(Q+c)λ+RM(2,8), for one j, one constant c, and one affine λ. On each level of Q the term (Q+c)λ is affine. So the section of each good fibre on its inactive level is a listed section of V_j on that level, or has weight at least 30, since weights are even. If the coset has no section of weight at most 14, every section has weight at least 16, on either level, and G≥48.

**Two or three equal sections.** Let the good fibre x have the inactive level Q=κ_x and the listed section R_x there, so that R_x is the word V_j+(Q+c)λ+p_x of fibre x on that level, up to a multiple of Q+κ_x and a constant, with p_x quadratic. On the active level Q=κ_x+1 the multiple of Q+κ_x is a constant, and (κ_x+c)λ and (κ_x+1+c)λ differ by λ. So there the word of fibre x is R_x+λ, up to a constant. Hence the active transform of fibre x is W_x(β)=±T_x(β+ℓ), where T_x is the transform of R_x on the opposite level, and ℓ is the linear part of λ, common to the three fibres.

At a frequency (β,γ), with γ dual to the labels, ĝ=Σ_x (−1)^{γ·a_x}W_x(β) over the three good labels a_x. Suppose fibres x and y carry the same section B and the third fibre z carries A. As γ runs over F₂², the vector ((−1)^{γ·a_x})_x runs over a subgroup H of order four of {±1}³, since the labels are distinct and so span F₂². H is cut out by v_w=1 if some label a_w is zero, and by v_xv_yv_z=1 otherwise, never by v_xv_y=1. With the signs of the W's included, the signs of the three terms run over a coset of H. So exactly two of the four γ give the two B terms equal signs. These two differ by an element h of H with h_x=h_y≠1, and h_z≠h_x, since (−1,−1,−1) is not in H. So for these two γ the A term has both signs relative to the B terms. The other two γ give the B terms opposite signs. With b=|T_B(β+ℓ)| and a=|T_A(β+ℓ)|, summing over γ gives |2b+a|+|2b−a|+2a. Summing over β,

    L1(ĝ) = Σ_β [2·max(2|T_B(β)|, |T_A(β)|) + 2|T_A(β)|],

and L1(ĝ)=6·L1(T) when the three sections are equal. The checker computes every such value also as the absolute sum of a ten-bit transform: the three fibres get pseudo-random distinct labels, signs, and a common linear shift, and for the configuration with the largest value at each node every assignment of labels and signs is tried. A repeated label changes the value, as a control shows.

**Configurations and leaves.** At each split node the checker lists every configuration of the three good sections with G<48, where G is the sum of their weights (30 for an unlisted section). It counts them a second time from the weight counts alone. Every configuration with G<48 has two or three equal sections. At each node the value L1(ĝ) turns out to depend only on the weights of the three sections, so the table gives the number of configurations for each pair (G, L1).

| t | wt M | κ on the good fibres | κ on E | Coset | G | L1(ĝ) | Configurations |
|---:|---:|---|---:|---|---:|---:|---:|
| 992 | 480 | 0, 0, 0 | 0 | V₁ | 30 | 8640 | 1 |
| 992 | 480 | 0, 0, 0 | 0 | V₁ | 44 | 11136 | 360 |
| 992 | 480 | 0, 0, 0 | 0 | V₁ | 46 | 10240 | 378 |
| 992 | 512 | 0, 0, 1 | 1 | V₁ | 40 | 11376 | 126 |
| 992 | 512 | 0, 0, 1 | 1 | V₁ | 42 | 10064 | 120 |
| 992 | 512 | 0, 0, 1 | 1 | V₃ | 46 | 10848 | 1 |
| 1056 | 512 | 0, 1, 1 | 0 | V₂ | 42 | 11104 | 3 |
| 1056 | 512 | 0, 1, 1 | 0 | V₃ | 44 | 11784 | 1 |
| 1056 | 512 | 0, 1, 1 | 0 | V₃ | 46 | 10208 | 2 |
| 1056 | 544 | 1, 1, 1 | 1 | V₂ | 36 | 11760 | 1 |
| 1056 | 544 | 1, 1, 1 | 1 | V₃ | 42 | 9696 | 1 |
| 1056 | 544 | 1, 1, 1 | 1 | V₄ | 42 | 11712 | 1 |

At each node the *active leaf* has the fibre rows, the row G≥G₀ with G₀ the least G of the node, and the row (1) restricted to the good fibres with the largest L1 of the node. It covers every configuration with G<48. The leaf G≥48 has the fibre rows and the row G≥48, and covers the rest. Their exact bounds are:

| t | wt M | Active leaf: G₀, L1 | Its bound | Leaf G≥48 |
|---:|---:|---|---:|---:|
| 992 | 480 | 30, 11136 | 805.07 | 834.21 |
| 992 | 512 | 40, 11376 | 765.07 | 826.21 |
| 1056 | 512 | 42, 11784 | 801.93 | 873.07 |
| 1056 | 544 | 36, 11760 | 784.50 | 865.07 |

At wt(q+M)=256 the nodes wt M=544 at t=992 and wt M=480 at t=1056 are Farkas leaves. They have no pattern of κ either. The branches wt(q+M)=512 and 768 are those of Theorem 2, with bounds at most 697.68. So w≤832 at t=992 and w≤872 at t=1056.

**Dependencies of Theorem 3.** Those of Theorem 2, with S3 (computed twice here) in place of S2, and the formula for L1(ĝ) above, which the checker also tests against direct transforms. The split leaves use one row 'w' of r10lp.md, the weight of u on the cell (1,0) with the floor 10. It coincides with a fibre row, so the split leaves do not depend on the normal forms of twisted8.md. The plain and Farkas leaves do, as in Theorem 2. Their largest bound is 697.68, and the two Farkas leaves at wt(q+M)=256 are also empty by the pattern of κ.

## Verification

From the degree11 directory:

    bash verify_top11_gap.sh

This takes about 15 seconds. It reruns the level-gap enumeration of fixedrad_end.md (level8_support, level8_lift.py, level8_scan, level8_glue) and [top11_gap_l1.cpp](top11_gap_l1.cpp), asserts the three rows of the table of records, and runs [check_top11_gap.py](check_top11_gap.py) with `--l1` on the output of top11_gap_l1.cpp.

The checker does the following.

* It recomputes the record constants from that output. For each t it takes the records with n′=t/2, the level limit 86 or 82 from one table that cites the level bound of fixedrad_end.md, and the largest L1 of the records within the limit. It asserts that these equal the constants (86, 13376) and (82, 13880) of the certificates. Run without `--l1`, it checks the certificates but says that the constants are not tied.
* It asserts that the file holds exactly the two cells with the bounds 848 and 896.
* It pins the local model: the 343 states, their bits, and the objective, against formulas in the raw integers of each state, and the level of every new row family. The rows for A live on q=0 and the row (1) on q=1.
* It verifies [top11_gap.json](top11_gap.json) in exact integer arithmetic, pointwise at every local state, together with the covering of all quadratic weights, the Dickson trees, and the adjacency of the record and non-record limits. Each case I tree is also checked by counting: its leaves contain exactly 13⁸ points of the Dickson grid.
* It recomputes the class-232 model directly and tests the identity (1) on random data.

Fourteen negative controls must be rejected: the record leaf without the row (1), the row (1) with the generic value 22806 of Cauchy-Schwarz, a non-record leaf that leaves h=90 uncovered, a tree child removed, a lower claimed bound, a missing weight leaf, the certificate applied to the cell (4,1), a file with the entry t=992 only, a split that skips a Dickson weight (seen by the count alone), the states with |x|=18 dropped, an objective that counts only the J one at z=0, the row for A on the level q=1, L1=12000 at t=992 changed consistently in code and file, and the record limit 86 on the level of 496 points. A fifteenth control, also rejected, reverses the sign of O in the row (1). That row is valid in either sign, so this control only shows that the certificate depends on the sign. The transcript is [top11_gap_checks.txt](top11_gap_checks.txt). The generator is [top11_gap_gen.py](top11_gap_gen.py) (3 seconds, needs highspy as r10lp_gen.py does).

For Theorem 2:

    bash verify_top11_gap41.sh

This takes about five minutes (4m53s in the transcript), almost all of it the brute force. It reruns the support and lift steps of fixedrad_end.md and asserts the four least sections of S1. It runs [top11_gap_fib.cpp](top11_gap_fib.cpp) (two seconds) and [top11_gap_fib_brute.cpp](top11_gap_fib_brute.cpp) (four and a half minutes) and asserts that both give the first line of the table of S2. Then [check_top11_gap41.py](check_top11_gap41.py) runs with `--valid` and `--fib` on the lift output and the scan. It reads S1 and S2 from them and asserts that they give its constants, and that its copy of the first lift line is that line. It pins the 343 local states and the objective. It asserts that the file holds exactly the two cells with the bounds 844 and 888. It verifies [top11_gap41.json](top11_gap41.json) in exact integer arithmetic. It derives the pattern of κ and the fibre floors of every node from the weights, derives the least G of every configuration from S1 and S2, checks that the leaves of each split cover all configurations, and recomputes the value 1440 from the section of weight 10.

Eighteen negative controls must be rejected:
* the aligned leaf without the row (1), and the row (1) with 12·1440
* a leaf G≥44, with its row changed too, where only 42 follows
* the node wt M=480 with the aligned leaf alone
* the node (1056, wt M=544) with no leaf
* a fibre split at a node with wt(q+M)=512, and a fibre row for the word f+u, whose quartic part vanishes on the fibres
* one multiplier lowered by one, which fails at one state by exactly one
* the state list cut to the X side
* the cell guard on another cell
* a claimed bound raised by four, and one lowered by four
* a file with one entry
* a lift output whose first line differs from the checker's copy
* floors of 12 on levels of 136 points
* the split of one node used at another
* missing weight leaves
* the certificate applied to the cell (5,0), which the cell guard rejects, and without it the weights of r10lp_check.row

The transcript is [top11_gap41_checks.txt](top11_gap41_checks.txt). The generator is [top11_gap41_gen.py](top11_gap41_gen.py) (4 seconds).

For Theorem 3:

    bash verify_top11_gap41r.sh

This takes about nineteen minutes (18m52s in the transcript), almost all of it the brute force of S3. It reruns the support and lift steps of fixedrad_end.md and asserts the four least sections of S1. It runs [top11_gap_secscan.cpp](top11_gap_secscan.cpp) and [top11_gap_secbrute.cpp](top11_gap_secbrute.cpp) with the cap 28 and compares their outputs as sets of lines. Then [check_top11_gap41r.py](check_top11_gap41r.py) runs on the lift output and the two lists. It imports the rows, the patterns of κ, and the fibre floors from check_top11_gap41.py, and asserts that those floors are the least weights of S1. It asserts that the two lists agree and recomputes the weight of every listed section. It asserts that each coset holds exactly one section of weight at most 14. It enumerates the configurations of every split node, counts them again from the weight counts (also up to G<56, where unlisted sections occur), and checks that the items of the node cover them. It computes each value L1(ĝ) by the formula and again by direct ten-bit transforms. It pins the 343 local states and the objective, asserts that the file holds exactly the two cells with the bounds 832 and 872, and verifies [top11_gap41r.json](top11_gap41r.json) in exact integer arithmetic.

Twenty-nine negative controls must be rejected:
* the active item without the row (1), with the value 6·1440 where two sections are equal, and with 11135, one below the pair value 11136 (its leaf stays valid)
* the active item raised to G≥32, where three equal sections give 30
* the other item raised to G≥50, above the other cosets at 48
* the node wt M=480 with the active item alone, or declared empty
* a fibre split, and an empty node, at wt(q+M)=512
* a Farkas leaf with no rows
* floors of 12 on levels of 136 points, and a floor 14 on levels of 120 points against S1
* one multiplier lowered by one, which fails at one state by exactly one
* the split of one node used at another, and missing weight leaves
* the state list cut to the X side, and the cell guard on another cell
* a claimed bound lowered by four and one raised by four, a file with one entry, and the bound 832 claimed from a largest leaf of 836.5
* one configuration dropped, an alignment value off by eight, and a direct value with two fibres on one label
* a listed weight lowered by two, the bound 16 for the other cosets raised to 18, a section line deleted with its total kept, a changed lift line, and one section dropped from the list of method 1

I also ran 38 code mutants of the checker. All are rejected, by the checks or by a control, except four that are equivalent or more conservative: the removal of the direct check, of the assertion that the labels are distinct, and of the sanity bound G≥floor, and the use of the largest G of the plain items in place of the least. The transcript is [top11_gap41r_checks.txt](top11_gap41r_checks.txt). The generator is [top11_gap41r_gen.py](top11_gap41r_gen.py) (3 seconds, needs highspy).

## Outlook (scratch)

Both tops sit in (5,0), at the case I leaves of the non-record branch, now with the rows of top11_rigid.md. There the row h≥90 at t=992 (h≥86 at t=1056) carries the bound. By top11_rigid.md, one more step of the level gap, to h=90 on 528 points and h=86 on 496 points, would give about 840 and 876. That needs the level-gap enumeration of fixedrad_end.md one level weight further, and the absolute sums of the active transforms of the new sections. Its small-section lemma fails there as it stands: at h=90 on 528 points and at h=86 on 496 points the moments of the lemma force a nonsingular 8-flat of weight at most 16, not 14. So the enumeration needs eight-bit supports of 16 points (r=6, 64 column labels), which level8_support does not reach.

In (4,1) the leaves G≥48 now carry the bounds, 834.21 at t=992 and 873.07 at t=1056. In floating point, fibre floors of 16 per level for the words of type f on all cells do not move them. Floors for the words of type u do: the coset of u is independent of that of f, and splitting it into the other cosets and the four lines gives at most 869.64 at t=1056 (so w≤868), while at t=992 the case u in the coset of V₁ stays at 834.21. Going below 48 for f, or handling u in the coset of V₁, needs the sections of weight 16 outside the four cosets, or an analogue of the row (1) for u.
