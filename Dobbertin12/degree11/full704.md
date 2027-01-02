# The final 29 residue classes at weight 704

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Result.** In the degree-nine reduction of the twelve-variable balanced nonlinearity problem, none of the [29 remaining models](full704_models.txt) at auxiliary weight 704 admits Walsh peak at most 72. This completes the [692-class comparison](progress704.md). The argument is computer-assisted. The [table of bounds](full704_bounds.txt) also gives exclusions at higher weights with the same cubic part and arbitrary lower terms.

## Two independent estimates

Use the [cubic reduction](../spectral/cubic.md) and [phase notation](phase576.md). The eleven-bit residue T and the sign phase q have the same cubic part A. Let B and C denote the two correction words, b the weight of X=(1+T)B, c the weight of C, w the weight of T, e the odd cost and D the even defect. Necessary conditions include

    D even,     D ≥ 1 + 7w/16 + 3b/4,     e ≥ 3c.

The term 1 comes from the required zero of the even half. At 704 the first two terms sum to 309. We first obtain a floor on D **for every phase** of a given residue. Separately we show that **every phase with the given cubic part** fails at or above a threshold D*. The comparison succeeds when the floor reaches D*. In particular the coordinate changes on q need not preserve the lower terms of T.

### The residue side

Let R(T) be the second binary digit of the integer sum of the monomials in T. By [integer expansion](b21_672.md), B=R(T)+G for some word G of degree at most four. On the support of X take the Gram matrix of the affine evaluations and the rectangular matrix pairing them with all quadratic-or-lower evaluations. Let their ranks be r and h. The entries are moments through order three. They are unchanged if X is replaced by (1+T)R(T), since the difference has degree at most seven on eleven variables. The [support argument](b688_phase.md) gives the following lower bound β on b.

* For r>0, take β=2h−r.
* For r=0 and h>0, take β=2h+2.
* Otherwise take β=0.

Indeed the affine evaluations span a space of dimension d≥h. If r=0 and h>0 the constant evaluation contributes another dimension, since it is nonzero and orthogonal to all the quadratic evaluations by degree. A subspace with internal pairing of rank r has radical dimension d−r, which cannot exceed its codimension.

All 27 boundary models have a nine-flat of weight 64. The [inactive cost theorem](ff704.md) gives b≥β+16. Its proof works for w≥704. The eight-flat it supplies can be deleted without changing either matrix. On that flat B has degree at most four, so extending the deleted word by zero gives degree at most seven.

The [input checker](check_full704.py) calculates these ranks and lists the nine-flats of weight 64. Write W for the Walsh transform of the **indicator** T. A flat with independent normals a,b and character values i,j in {−1,1} has weight 64 exactly when

    704 + iW(a) + jW(b) + ijW(a+b) = 256.

Each nontrivial magnitude is at most 192 by direct evaluation, so all three here must be at least 64. We take the basis a<b<a+b in numerical order with binary addition. The [input table](full704_inputs.txt) gives model, r, h, β, flat count, b floor and even D floor, including the next two improvements.

### Two equality cases

The support outside the deleted eight-flat F has at least β points. At equality its affine span has dimension d−1 with d=h for b190 and d=h+1 for b280. Write K for the left kernel of the rectangular pairing. In the first case every equation in K vanishes on the residual support. In the second, every such affine word is constant there, since the kernel of the pairing on the affine evaluation space is then one-dimensional and contains the constant. We test these consequences over the binary field.

* **b190.** The ranks are 2 and 7. If b=28 the twelve residual points lie in the common zero set of K, an affine six-flat. In the first minimum nine-flat try each of its seven inactive eight-flats as F. Require G=R(T) on all inactive points outside the union of F with the six-flat. Each system in the 562 coefficients of G is inconsistent. Thus b≥30 by evenness and D≥332.
* **b280.** The ranks are 0 and 9. If b=36 the twenty residual points have fixed coordinates 0 and 10, numbering from zero. The same test with coordinate 10 fixed to zero gives fourteen inconsistent systems, seven choices of F times two choices of coordinate 0. Thus some point of X has coordinate 10 equal to one. All four minimum nine-flats lie in the zero level of that coordinate. After deletion in **any** of them the residual coordinate must therefore be one. All sixteen points in the zero level must belong to every one of the four flats, whose intersection is empty. Thus b≥38 and D≥338.

The [six-bit fibre arguments](boundary_ff704.md) give stronger bounds for b102, b177, b181, b265 and b312. The same method [for h80](h80_ff704.md) gives b≥48. A [five-bit variant](b210_ff704.md) gives b≥48 for b210.

### The phase side

For each cubic part enumerate the quadratic coefficients of q up to [affine equivalence and affine addition](fp704.md). The generator covers all 2^44 possibilities after quotienting by translations. Repetition of an orbit is harmless. We can reuse the b190 run for b323 since replacing variable i of the former by the variable with mask in position i of the following list gives the latter cubic part.

    1024 32 64 2 4 8 16 256 128 1 512

For each generated mask use the [moment lower bound](moment688.md) on c. Write Gᵢⱼ for the pairing of evaluations of degrees at most i and j on the support of C. The bound is

    c ≥ rank G₃₃ + 2(1 + rank G₂₄ − rank G₂₃).

Let Hⱼ be the sum over all frequencies of max(0, |Wq|/16−j), where Wq transforms the **sign** of q. With m=1024+D/2 the [spectral bound](phase576.md) gives

    e ≤ floor(min_{0≤j≤3} (Hⱼ + jm)/2) − 128 − 4D.

Indeed the minimum bounds the sum of the m largest magnitudes in units of 16. It is exact because these units are integral and fewer than m exceed three by Parseval. Each expression before rounding decreases with D. For surviving phases impose the [dual Walsh bound](dual_fl704.md), using integer multipliers to exploit the pointwise restrictions on the transform of the ternary word. Each tested inequality holds for every larger D, with nonpositive slope. No intermediate budget is discarded on the basis of an endpoint alone.

The [run table](full704_runs.txt) gives the model, generator option, starting D, cover size, number passing the moment and spectral test, number passing the dual test, and largest D still possible among those masks. A dash means none survived at the starting D. Thus D* is the starting value or two above the last column. Two further comparisons are useful.

* **b210.** Of 108,716 masks, 22 pass the first test. [Four-bit fibres](b210_fp704.md) exclude 21 and force D≤344 for the last. This supplies D*=346. The same proof gives a second way to exclude the last mask directly at 704.
* **b279.** Eight masks pass the first test at D≥324. The [section argument](fl704.md) handles all eight at that lower threshold and also gives a uniform result. Already at 704 the floor D≥336 exceeds the last D in the table.

The [comparison checker](summarize_full704.py) verifies D≥D* row by row. For example, b363 has 113,642,079 generated masks, 12,762 after the first test and 24 after the dual test. Those 24 require D≤324, whereas the residue gives D≥334.

## Other weights

There are 28 phase runs for 29 models. The 20 rows marked 704 in the last column of the [bounds table](full704_bounds.txt) require only 19 runs, since b190 and b323 share a cubic part. For those rows **all weights from 704 onward are excluded for the indicated cubic parts**, up to arbitrary linear changes and arbitrary quadratic and affine terms. At 704 this uses the full classification of admissible residues. At higher weights the proofs below restore any lower terms needed for a residue-side calculation. The other nine rows give sufficient thresholds of 752, 760 or 792. The table makes no claim of sharpness at the intermediate weights.

First, the phase bound D* only uses A. The square matrix rank r is the rank of the dual of the third divided power of A and is independent of lower terms. If r>0 the constant vector is nonzero and orthogonal to the affine evaluations, so b≥r+2 by the same Gram argument. For r=0 use b≥0. Write b₀ for this lower bound. A sufficient condition for exclusion is

    16 + 7w + 12b₀ > 16(D*−2).

This uses evenness of D. The following refinements close gaps below this scalar threshold.

* [b190 and b323](b190_fl704.md) use small-weight completions of the cubic part. [b210](b210_fp704.md) and [b279](fl704.md) have separate section proofs.
* [b362, b363 and h101](uniform_fl704.md) use moment relations for arbitrary quadratic coefficients and enumerations on quadratic sections.
* The [additional comparison](check_more704.py) covers thirteen more cubic parts. The [limits file](more704_limits.txt) gives a stopping weight satisfying the scalar test and the required D* for each. Apply the phase generator to **T itself**. For each generated quadratic mask and every linear index a the weight below half is 1024−|W(a)|/2, where W transforms the sign of the resulting cubic. Adding the constant that makes the coefficient positive gives that weight. Affine changes of inputs transport these words and preserve the test. The [enumerator](b190_fl704.cpp) returns all 303 occurrences strictly between 704 and the respective stopping weights. The [records](more704_completions.txt) give model, quadratic mask, linear mask, constant and weight. Counts may include repeated affine classes.

For these 303 words recompute β, adding 16 if needed and a nine-flat of weight 64 is found. For the latter search replace 704 by w in the indicator equation above. One of the three nonzero frequencies must have magnitude at least (w−256)/3. The [checks](more704_checks.txt) give ranks, use of a flat and the D floor before the last four b177 cases.

* Four b102 completions at 736 have r=0 and h=5. Equality b=28 after the flat test would put the twelve residual points on a common level of six independent linear forms, by the same argument as for b280. All seven choices of inactive eight-flat and all 64 levels give inconsistent interpolation systems for each completion. Thus b≥30 and D≥346.
* For b177 two words at 736 and two at 768 need a further test. The [fibre calculation](boundary_ff704.md#four-residues-of-higher-weight-with-the-same-cubic-part) gives D≥360 and D≥362 respectively. Both exceed the required 358.

## Implementation and verification

Run `bash verify_full704.sh quick` for the residue ranks, equality checks, table comparisons and b279 arithmetic. Run `bash verify_full704.sh` for the complete new stage, including the higher-weight calculations and regeneration of the large phase covers. The latter takes substantial CPU time. Independent batches can use `bash verify_full704.sh phases b236 b237` with any list of model identifiers. Use Bash, Python 3 with NumPy, GNU C++17 on x86-64 with BMI2 and AVX2, and assertions enabled. The [overall guide](progress704.md#verification) gives the earlier stages.

The [screen](screen_full704.cpp) uses a faster one-sided rank calculation before evaluating the [full moment matrices](moment688.cpp). Delete zero rows and columns of G₃₃, leaving the block form

    [ 0  J ]
    [ Jᵀ Y ]

on the 55 pairs and 165 triples. J is independent of the quadratic mask. Put a=rank J and let K be a basis matrix of its right kernel. Splitting off the a paired pivots gives rank G₃₃=2a+rank(KᵀYK). For G₂₄ the same a pivots against triples leave the linear rows and the left kernel of J against quartics. Let u be their rank there. Thus rank G₂₄−rank G₂₃=u. For a preliminary lower bound one may use only the first 128 columns of the restricted Y block and project the quartic columns into 64 bits. Both operations can only decrease the ranks. All entries before rank calculation are affine-linear in the quadratic mask, so the code tabulates them by bytes. It stops a rank calculation once its lower bound suffices.

Every preliminary survivor is tested using the full matrices. The screen checks the spectral bound by a direct sort for every surviving mask. Every 65,536th input starting with the first also receives both checks, even if the preliminary test would discard it. The screen emits the quadratic mask, moment floor, spectral cap at the starting D, largest allowed D, and the four Hⱼ. The [dual filter](dual_fl704.cpp) reduces the largest D or removes the mask. For the 28 covers together, **693,739,061** generated masks give **49,834** after the first test and **5,432** after the dual test. These last masks are subject to the independent defect floors and the two section comparisons above. They are not candidates for the original Boolean function after those comparisons.
