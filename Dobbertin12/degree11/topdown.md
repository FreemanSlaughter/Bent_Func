# Top-down work in degrees nine and eleven

**Work in progress.** Each note below carries its own status, summarized in the last section. This page collects the attack on the largest open weights. It is updated with every push. Statements marked scratch are findings of the agents that have not yet been written up or checked. The unrestricted question remains open.

The open weights are attacked from both ends. The [bottom-up guide](progress712.md) classifies the residue at the least open weight and excludes the classes by phase tests. Its cost follows the number of classes, which grows toward the middle of the range. The work here needs no classification. Joint spectral inequalities force the largest weights into a few rigid spectral types, which are then excluded one at a time.

## Degree nine

In the [cubic reduction](../spectral/cubic.md) T is a cubic on eleven bits and w=wt T. The [joint spectral bounds](upper712.md) give w≤920. The open weights are 720 and the multiples of eight from 736 through 920.

*Even spectra.* The last type at 920 had rank two for Ξ, p=512, D=412, c=100, and b equal to 4 or 8. It is now closed, see below, so the top is **912**. [top9_even912.md](top9_even912.md) lists the even types that remain at 912 and 904, using c≡0 modulo four for even spectra from the first [congruence](differences712.md).

| w | k=0 | k=1, p=512 | k=2, p=768 |
|---:|---|---|---|
| 912 | p=1024 excluded. p=0 reduces to 18 pairs (D,c), open | D=404: 21 of 24 lists excluded, three s-periodic lists open. D=408: b=10 and part of b=8 excluded, the rest open | D=408: c=100 excluded, and c=96 when g vanishes off the quadric. The rest of c=96 open |
| 904 | impossible by divisibility | D=400 excluded. D=404: b=8 and b=10 excluded, b=4 open. D=408 open | D=404 and 408, open |

*The rank-four type at 912.* [top9_even2.md](top9_even2.md) proves that when Ξ has rank four, A vanishes on V×V×V for V=im Ξ, so q is quadratic on every coset of V. With a global congruence, Σ G≡c modulo eight, this excludes c=100 for the type k=2, p=768, D=408 at 912, where the ordinary slack is zero. It also excludes c=96 when g=x−2v vanishes off the odd quadric, and when a residue ε of the fibre sums modulo eight equals 4. What remains of this type is c=96 with ε=0 and g nonzero somewhere off the quadric. For k=0 the note excludes c=80 with z₁≤15. [verify_top9_even2.sh](verify_top9_even2.sh) passes in 15 seconds. Not yet refereed.

The exclusions in the table use a test modulo eight on the residue H=hat T/8, checked exactly. Two uniform inequalities for rank two with p=512 are proved as well: 84D+67c≤41216 when the second difference κ on V is 0, and 497D+390c≤243712 when κ=1. Notes: top9_even*.

*Odd spectra.* The [joint inequalities](upper712.md#odd-spectrum-localizing-both-correlations) bound w separately for each k, where 2k is the rank of Ξ.

| k | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| w at most | 856 | 840 | 880 | 912 | 904 | **888** |

The bound 904 at k=4 uses the second projection onto the fibres along the radical of Ξ. [top9_odd.md](top9_odd.md) adds exceptions to that projection: positions where the fibre sums T′ are not divisible by 32, counted by L1 on the Walsh support of χ. Exact certificates give **w≤888 for k=5**, with fibres that are pairs along a radical line. At k=3 and w=912 they force c=94, exclude the class with all T′≡0 modulo 32, also at 904, and the class (c) with L1≤6, and bound L1≤31. At k=4 and w=904 they force L1≥10 when c=98 and L1≥18 when c=102. At k=2 the type at 880 is rigid: c=94, D=392, every position of W has r=σ, so T′=32 on all sixteen fibres, and exactly one item of cost 64 occurs. [check_top9_odd.py](check_top9_odd.py) passes in eleven seconds. Not yet refereed.

The fibre sums along the radical of Ξ cannot close k=3 at 912 alone: in floating point, an optimum of the remaining class uses only free states and satisfies every fibre identity. What they miss is the behavior of r on the cosets of V other than W, 31 of them at k=3 and 127 at k=2. Two routes are open. A proof that c≥98 at k=3, in the style of the Parseval count of upper712.md that gives this at k=4 and 5, would close both k=3 at 912 and k=2 at 880. And at k=2, where r is quadratic on every coset, a two-level program over the types of the cosets could be tied to the fibre sums. The first target remains k=3, so that every odd spectrum has w≤904.

*The last type at 920 is excluded, so w≤912. Confirmed by a referee.* [top9_even920.md](top9_even920.md) proves that when Ξ has rank two, the double contraction of A along its image vanishes, so the second difference of the phase along that plane is a constant κ. Every fibre of the comparison for p=512 then has the same sign product. [upper712.md](upper712.md) already prices a constant product: κ=0 costs at least 2400 and κ=1 at least 1400, and both exceed the total slack of 1296 in the type at 920. The [check](verify_top9_even.sh) runs in a second and passes. A referee read the proof line by line, tested the lemma on thousands of random and structured cubics and by an exhaustive search over forms made of up to eight coordinate triples, and recomputed every constant of the slack count. Its report is on the [review page](reviews.md).

*Earlier scratch findings on that type.* These were found before the lemma and are not needed for it.

* A point with Y₁=r costs at least 1040 in the fibre slack, so z₁≤1.
* An empty nine-flat is impossible. The restricted transform is 8S with S a signed sum of four values of x, so S is divisible by sixteen and ΣS²=4096, while |x|≤5 and each position with |x|≥4 costs at least 496.
* Hence every hyperplane contains at least 24 points of C, and at least 32 with Kasami-Tokura.
* A linear program with these facts and the split identities for each character is still feasible, and it forces z₁=0. So these facts alone do not close 920.

## Degree eleven

In the [rank-ten normalization](allranks.md) t=wt T is 992, 1024, or 1056, and w=wt J. The [rank-pair program](r10lp.md) bounds w in each cell (i,j)=(rank P/2, rank(P+Q)/2) with exact certificates. The column maxima are 948, 800, and 984, all in the column i=5.

| t | Largest cells |
|---:|---|
| 992 | (5,0) 948, (4,1) 872, (5,1) 828, (3,2) 808 |
| 1024 | (5,2) 800, (5,1) 768, (5,3) 756, (5,0) 748 |
| 1056 | (5,0) 984, (4,1) 912, (5,1) 872, (3,2) 844 |

The program uses only coding-theoretic floors, and the four floors are sharp. Facts proved since then are not in it. In particular the correction must [vary along the radical](fixedrad_end.md), so L≠0. The lead is the step that lowered the degree-nine bound: keep the same signed variable in two correlations instead of bounding each by its absolute value. Notes: top11*.

*The cell (5,0) drops to 896 at t=992 and 944 at t=1056. Confirmed by a referee.* [top11_rows.md](top11_rows.md) splits the cell by the cubic parts of the two ζ words and proves two lemmas, A and B, for the new rows. Exact integer certificates in [top11.json](top11.json) are checked by [check_top11.py](check_top11.py), and [verify_top11.sh](verify_top11.sh) passes in four seconds with its negative controls rejected. The [current table](top11_table.md) shows the changed entries in bold. At t=1024 the split gives nothing, and the maximum stays 800. A referee rederived both lemmas, checked that the split is exhaustive, tested the lemmas on 182 functions in the cell (5,0) from a symmetric family over GF(1024), checked every row on 96 such functions, and verified all certificates with independent code. The gap method below lowers the cell further.

*The top is now one rigid case.* At t=992 every branch of the cell (5,0) with q+M≠0 is infeasible, with Farkas certificates from the rows of [r10lp.md](r10lp.md), so the top of that cell has M=q as well as P=Q. At t=1056 the branches with wt(q+M)=512 are bounded by 652 and 648, so the top there also comes from M=q. This rigid case is the next target. After it come (4,1) at 872 and 912, (5,1) at 828 and 872, (3,2) at 808 and 844, and (5,2) at 800 for t=1024. Several further ideas gave no gain in floating point and are recorded in [top11_rows.md](top11_rows.md): joint signed-correlation rows, a joint program for the two sides with cross Parseval rows, cross branching on Dickson weights in (4,1), and the same cubic split in the cells with j=1 and at t=1024. Notes on the rigid case: top11_rigid*.

*A gap for the varying radical.* A second line of attack tries the method of [fixedrad_end.md](fixedrad_end.md) for L≠0. In the cell (5,0) with M=q, the level object on the X side is (q,F₀), with F₀ in a coset of B. This is the same ten-bit coset and level problem as in that note, on the level q=0. Its level-gap records, with the largest absolute sums of the transform of the active level (11296, 13376, and 13880, recomputed in [top11_gap_l1.cpp](top11_gap_l1.cpp)) and the cubic split above, give (5,0) at most **848** at t=992 and at most **896** at t=1056. [top11_gap.md](top11_gap.md) proves this with exact certificates in [top11_gap.json](top11_gap.json). [verify_top11_gap.sh](verify_top11_gap.sh) reruns the level-gap enumeration, recomputes the absolute sums, and checks the certificates in 21 seconds, with eight negative controls rejected. *The cell (4,1) drops to 844 at t=992 and 888 at t=1056.* The same note treats (4,1), where the top has wt(q+M)=256, so q+M is a product of two affine forms. The radical V of P+Q splits the ten-space into four fibres, cosets of V, and every word of the program restricts on each fibre to an eight-bit section with quartic part Γ(P|V). Two facts on such sections do the work. S1, from the support and lift step of fixedrad_end.md, says the least sections have weight 10 on a level of 136 points and 12 on a level of 120 points. S2, computed twice by [top11_gap_fib.cpp](top11_gap_fib.cpp) and the brute force [top11_gap_fib_brute.cpp](top11_gap_fib_brute.cpp), says the coset of the section of weight 10 has no other section of weight at most 20 on a level of 136 points. The one configuration that survives has the three good fibres aligned, and then the active transform row with absolute sum 6·1440=8640 bounds it by 716. Exact certificates are in [top11_gap41.json](top11_gap41.json), checked by [check_top11_gap41.py](check_top11_gap41.py). Its verification script [verify_top11_gap41.sh](verify_top11_gap41.sh) reruns the scan, the brute force, and the certificate check in four minutes, and reproduces its transcript. This part does not use Lemmas A and B.

Referees confirmed both parts, see the [review page](reviews.md): 848 and 896 for (5,0), and 844 and 888 for (4,1), the latter with corrections to the text and the checker that do not affect the bounds. So the column maxima are **848** at t=992 and **896** at t=1056, both in the cell (5,0), followed by (4,1) at 844 and 888 and (5,1) at 828 and 872. The referee of (4,1) found that the section coset has next weight 24 rather than 22 on a level of 136 points, which gives an exact certificate for **840** in (4,1) at t=992, and probably 884 at t=1056 with four more changes. These improvements are not yet in the repository.

*The rigid case I of (5,0): 844 and 888.* [top11_rigid.md](top11_rigid.md) replaces only the case I trees of the non-record leaves of top11_gap.json, where M=q. It adds two row families valid in that case: rows for a 16-digit word of S_X=X₀+X₁, which is quartic or lower by a new digit lemma, and rows that treat the quadratic ζ as a new level, with the floors of r10lp.md for its class. Exact certificates give **w≤844 at t=992 and w≤888 at t=1056** in (5,0), equal to the bounds of (4,1). [verify_top11_rigid.sh](verify_top11_rigid.sh) passes in eight seconds with 14 negative controls rejected. **Confirmed by a referee**, who tested the 16-digit lemma on 828 case I sides of actual functions and showed that the class table follows from Dickson and Arf alone. So the confirmed column maxima are **844** at t=992 and **888** at t=1056, reached in both (5,0) and (4,1).

*Theorem 3: (4,1) at 832 and 872.* top11_gap.md now has a third theorem, not yet refereed, which replaces S2 by lists of sections in all four cosets of S1 and handles two equal sections in the aligned leaf. It gives w≤832 at t=992 and w≤872 at t=1056 in (4,1). The new fact S3 lists every section of weight at most 28 in the cosets of all four lift lines, on both levels, 10,585 sections, computed twice by a scan and by a brute force over 2²⁷ quadratic parts. Every configuration of the three good fibres with G<48 has two or three equal sections, and for these the absolute sum of the active transform has a closed formula, which the checker compares with 1,375 direct transforms. [verify_top11_gap41r.sh](verify_top11_gap41r.sh) passes in 19 minutes with 29 negative controls rejected. If it holds, (5,0) alone sets the column maxima 844 and 888, and (5,1) at 828 and 872 comes next. An agent is working on (5,1). Notes: top11_c51*. The [current table](top11_table.md) shows this. The note depends on the cubic split of top11_rows.md, and neither note has been refereed yet.

## Status of the notes

| Note | Claim | Check | Referee |
|---|---|---|---|
|[top9_even920.md](top9_even920.md)|last type at 920 excluded, w≤912|[verify_top9_even.sh](verify_top9_even.sh), passes|confirmed, see [reviews](reviews.md)|
|[top9_even912.md](top9_even912.md)|even types at 912 and 904, with partial exclusions|[verify_top9_even.sh](verify_top9_even.sh), passes in 14 s|not yet|
|[top9_even2.md](top9_even2.md)|rank four forces A=0 on V. At 912, k=2, D=408: c=100 excluded, c=96 partly. k=0: c=80 with z₁≤15 excluded|[verify_top9_even2.sh](verify_top9_even2.sh), passes in 15 s|not yet|
|[top9_odd.md](top9_odd.md)|odd spectra: w≤888 for k=5, partial exclusions for k=3 at 912 and k=4 at 904, the rigid type at 880 for k=2|[check_top9_odd.py](check_top9_odd.py), passes in 11 s|not yet|
|[top11_rows.md](top11_rows.md)|cell (5,0): w≤896 at t=992 and w≤944 at t=1056, and M=q there at t=992|[verify_top11.sh](verify_top11.sh), passes|confirmed, see [reviews](reviews.md)|
|[top11_gap.md](top11_gap.md), Theorem 1|cell (5,0): w≤848 at t=992 and w≤896 at t=1056|[verify_top11_gap.sh](verify_top11_gap.sh), passes in 21 s|confirmed, see [reviews](reviews.md)|
|[top11_rigid.md](top11_rigid.md)|cell (5,0): w≤844 at t=992 and w≤888 at t=1056|[verify_top11_rigid.sh](verify_top11_rigid.sh), passes in 8 s|confirmed, see [reviews](reviews.md)|
|[top11_gap.md](top11_gap.md), Theorem 3|cell (4,1): w≤832 at t=992 and w≤872 at t=1056|[verify_top11_gap41r.sh](verify_top11_gap41r.sh), passes in 19 min|in progress|
|[top11_gap.md](top11_gap.md), Theorem 2|cell (4,1): w≤844 at t=992 and w≤888 at t=1056|[verify_top11_gap41.sh](verify_top11_gap41.sh), passes in 4 min|confirmed with corrections, see [reviews](reviews.md)|
