# Ruling out a family of phases by its fixed rows

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Result.** The [bounds table](phase712_bounds.txt) gives 83 exclusions by cubic part. In each row, once the even defect reaches the number in column six, **every quadratic completion of the phase fails**, including at larger weights. This gives the phase comparison for [weights 712 and 728](progress712.md) and all 2,353 classes in the [low-section table](lowodd712_index.txt). No claim about a lower defect follows from a row.

## A bound before specifying the quadratic part

Work over the binary field. Let g denote the quadratic part of the phase q with its cubic part A fixed. Use the [support moments](moment688.md) on S, the support of the odd correction of size c. Write J for the block of quadratic against cubic monomials and a for its rank. This block depends only on the sixth part of the correction, hence on A. After dropping zero rows and columns the degree-three Gram matrix has form

    [ 0   J ]
    [ Jᵀ  Y ].

Take a basis matrix K of the right kernel of J. Eliminating a nonsingular block of size 2a gives rank 2a + rank M, with M=KᵀYK. In the matrix of degrees at most two against degrees at most four eliminate the same a pivots of J. The remaining block H pairs the linear monomials and a basis of the left kernel of J against the quartic monomials. The constant row vanishes. The moment inequality gives

    c ≥ 2(1+a+rank H) + rank M.                                    (1)

Both H and M are affine functions of g. Only degrees five and six of the correction contribute. These come from pairs of distinct cubic monomials and from one cubic times one quadratic, since every other product has degree at most four. One may postmultiply H by any fixed matrix as this can only decrease its rank.

**Family lemma.** Consider all g+v with v in a binary space V. Write ΔH(v)=H(g+v)−H(g) and define ΔM likewise. Let W be the span of all rows of the ΔH(v), and let the columns of E be a basis of the common kernel of the ΔM(v). These two spaces require only a basis of V. Put

    u = dim(W + row H(g)) − dim W,
    r = rank(Eᵀ M(g)),     s = rank(Eᵀ M(g) E).

Every completion in this family satisfies

    c ≥ 2(1+a+u) + 2r−s.                                           (2)

Indeed reduction modulo W preserves the projected rows throughout the family. By symmetry the rows EᵀM are also fixed. For the symmetric form of any completion, quotient the ambient space by its radical. This nonsingular quotient has dimension equal to the completed rank. The image of the column space of E has dimension r there, and its own radical has dimension r−s. The latter dimension is at most its codimension in the quotient, giving rank at least 2r−s. This proves (2).

In particular, the weaker bound with r in place of 2r−s is valid. Both bounds compare a whole family to a single ceiling on c. For instance, row e46 represents 4,483,945,857,024 masks in 33,408 families of dimension 27. The comparison discards every one before individual Walsh calculations.

## Bounds on the residue and phase

Use the [two corrections](phase576.md) and let r₀=2k be the rank of Ξ. The [Gram argument](full704.md#the-residue-side) gives b≥β and the [minimum nine-flat bound](ff704.md) gives b≥β+16 on the e rows. The presence of a nine-flat of weight 64 follows from the [joint classification](lowodd712.md). The [second pencil](n1_high712.md) gives b≥40 on n1. On q0 through q19 the [eight-section argument](net_high728.md) excludes K=0 in its notation, so at least 16 points can be deleted on the zero label without changing the moments. Again b≥β+16 suffices. The remaining rows use β alone.

The defect D is at least 1+7w/16+3b/4. The support of the ternary word v in the [spectral reduction](../spectral/cubic.md) is even since its sum is 4Y₁(0). Thus 1024+D/2 is even and D is divisible by four. We use ordinary even rounding in the e, n and h computations, and rounding to four for the q rows. Lower bounds can always be weakened. When multiple residues share a cubic part, take the smallest resulting floor.

Let d be this floor. For odd spectra apply the [joint spectral bound](upper712.md) at D=d. For even spectra the quadratic digit has rank 2k, so its weight p is at least 1024−1024/2^k. Use

    3c ≤ e ≤ 1920 − 7d/2 − p/4.

Take the larger of the two even integer ceilings on c. Any branch exceeding this ceiling fails. The [individual comparison](full704.md) for a surviving g takes the largest 1024+d/2 absolute Walsh coefficients of the sign of q. Their sum divided by 32, less 128+4d, bounds e from above. This bound decreases for larger even d by Parseval. The fast implementation sums positive parts above the four thresholds 0,16,32,48 and adds the threshold times the number retained. The smallest of these bounds equals the sorted sum because at most 1024 magnitudes are at least 64 and all magnitudes are multiples of 16.

None of these comparisons requires a change of variables of q to preserve the lower terms of T. The last column gives a weight from which even the universal b≥r₀+2 forces D≥d, allowing **arbitrary lower terms of T**. In particular all 49 e rows apply at every weight at least 800.

## How the calculation covers all phases

The [bounds](phase712_bounds.txt) list tag, number of residues, r₀, weight attaining the floor, b bound there, d, odd and even caps on c, their maximum, and the first weight guaranteed by r₀+2. The [checker](check_phase712.py) computes the moments of each residue. Row numbers start at zero.

* e0–e48 use the [49 cubic parts](lowodd712_tops.txt) in the [joint index](lowodd712_index.txt). The first six agree with b0–b5 at 712.
* n0,n1 are the last two [low rows](low712_models.txt) at 712. h0,h1 use its [high rows](high712_models.txt).
* q0–q19 are the [quadratic sections](net728_models.txt) at 728. q20–q29 follow in [high-section order](high728_models.txt).

As in the [phase cover](fp704.md), drop affine terms and quotient the 55 quadratic positions by the eleven independent contractions of A arising from translations. The [generator](gen_family712.cpp) uses the same verified affine substitutions on the quotient of dimension 44. To form an invariant tail V it starts with basis vectors whose least monomial mask is at least 2^k for the recorded parameter k<11. For k=11 it uses the last eleven basis vectors instead. It closes the span under the linear parts. This choice affects speed only. The generator checks invariance, lifts each projected basis element using **all** its summands, and checks the induced action including the affine offset. The orbit calculation runs on the quotient by V. Its weighted count must equal 2^(44−dim V). Lifting each representative with the entire V covers the original space up to the verified substitutions. Using a subgroup can repeat work.

The [family checker](family712.cpp) chooses convenient lifts of the tail modulo contractions. A change of lift just translates q up to affine terms. It builds nested spaces of possible variations by adjoining one independent direction at a time. In reverse order, each branch fixes one more coefficient. Gaussian elimination finds a common basis in which the fixed rows come first at every depth. The checker verifies independence and the required zeros on the coefficient matrices. With leftmost pivots the number of pivots in the first block of columns gives the rank of the fixed principal block. In symmetric mode it uses (2) and also checks eleven independent constant rows of H. Plain mode uses r alone and leaves the last step to the individual comparison. The checker accounts for 2^t masks on any discarded branch of dimension t.

The [run table](phase712_runs.txt) records tag, mode, parameter k, dimension of V, representatives, masks represented, masks sent to the individual comparison, exact moment checks including periodic cross-checks, and survivors. The five rows marked large or quick instead use the original [generator](gen_fp704.cpp) directly, with the full cover counted as a single run. All survivor counts are zero. Counts before the final test measure work in a cover and need not be numbers of inequivalent functions.
