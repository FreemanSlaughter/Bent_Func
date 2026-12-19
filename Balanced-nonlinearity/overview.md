# Balanced nonlinearity and rotation symmetry

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Two restrictions of Dobbertin’s conjecture in twelve variables have sharp answers. At algebraic degree at most eight the maximum balanced nonlinearity is **2008**. For unrestricted changes to a quadratic bent function inside an affine nine-flat the maximum is **2010**. These are different families. The conjectured value for all balanced functions remains 2010. The arguments here leave open the possibility of 2012.

For a Boolean function $f$ on $l$ bits, let $W_f$ denote the unnormalized Walsh transform of its sign $(-1)^f$. Its nonlinearity, the distance to the nearest affine function, is
$$
 \operatorname{NL}(f)=2^{l-1}-\tfrac12\max_u |W_f(u)|.
$$
Balance means $W_f(0)=0$. Bentness means $|W_f|=2^{l/2}$ everywhere. An affine $k$-flat is a translate of a $k$-dimensional binary subspace.

## Guide to the proofs

1. **Degree at most eight.** The proof uses sums on six-flats to give a sharp bound in twelve variables and a degree bound in every even dimension from twelve onward.
2. **Changes on a nine-flat.** A nine-bit spectral problem reduces to rounding a function on four bits. The result also covers some nonquadratic bent functions.
3. **Quadratic residues.** A separate refinement bounds the ranks possible when two restrictions of a Walsh residue are quadratic.
4. **Eleven variables.** At nonlinearity 1000, every frequency hyperplane with only magnitudes 16 and 48 must have at least 28 entries of magnitude 16. The previous bound was 22.
5. **Seven hyperplanes together.** In the case where the even values of $W_f/16$ occupy an eight-flat, there can be at most 88 zeros in the entire spectrum. Existence remains open.
6. **Rotation symmetry.** For powers of two the Stănică–Maitra conjecture holds within the completed Maiorana–McFarland class. An orbit count excludes homogeneous odd degrees in additional infinite families of dimensions without a class restriction.

These AI-assisted research drafts have not been peer reviewed. The proofs are analytic. The accompanying programs check examples, numerical identities and short lists. Some references are recent preprints. No claim of publication priority is made.
