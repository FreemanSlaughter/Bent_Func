# Optimal words for RM(1,13)

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

## Supplement to the covering radius proof

The two-page main paper proves $\rho(\mathrm{RM}(1,13))=4048$ independently of this supplement. Here a word is **optimal** if its minimum Hamming distance to an affine truth table is 4048. Equivalently, the largest absolute value of its unnormalized Walsh transform is 96.

**Local structure.** Starting with either of two direct sums, we classify all optimal changes confined to a fixed 128-point subspace. Each family has 896 members and represents the same 17 extended-affine classes. Nine classes have no affine derivative in any nonzero direction. Even if changes may occur anywhere, the only other optima within 48 bit flips of either center are the 60 at distance 32 and the 192 at distance 48 in its family.

**Counting.** The selector family built from three seeds and the nine additional classes together give the following lower bound for the total number of extended-affine classes of optima.
$$
 387052371941681947808045417065668 + 9 = 387052371941681947808045417065677.
$$

**All optima.** Sections 7 through 10 prove that every Walsh coefficient of every optimal word is divisible by eight. Consequently the algebraic degree is at most eleven. The last two sections restrict the quadratic parity of the quotient. Whether every optimum has all Walsh coefficients divisible by sixteen remains unresolved here.

Notation is local to each section. All finite computations can be repeated with Python 3.10 or later and its standard library. Run **sh run.sh** in the archive. This AI-assisted research draft has not undergone peer review or formal verification. No claim of priority is made.
