# [Counterexamples to Nagy’s Problems 1 and 2 (PDF)](Nagy-Counterexamples.pdf)

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

The [one-page summary](Nagy-Counterexamples.pdf) states both questions and gives four counterexamples. The [Problem 1 paper](bent-case/bent-counterexample.pdf) shows that the proposed distance bound fails even for vectorial bent functions. The [Problem 2 paper](nagy/affine-distance.pdf) gives a four-input pair whose distances to affine maps are 8 and 9 despite CCZ-equivalence.

---

## Homogeneous bent functions have unbounded degree

[**Problem 4.6 in one page (PDF)**](Homogeneous-bent/problem-4.6.pdf) · [Proofs of 4.6 and 4.31](Homogeneous-bent/homogeneous-bent.pdf) · [Examples and checks](Homogeneous-bent/) · [Provenance and literature](Homogeneous-bent/LITERATURE.md)

**Problem 4.6 has an affirmative answer.** An 11-point design gives a homogeneous bent function on 22 variables with 22,176 monomials, all of degree five. [Polujan and Pott](https://arxiv.org/pdf/1908.11271v5#page=2) and [Carlet et al.](https://arxiv.org/pdf/2511.12652v1#page=4) recorded that existence above degree three was unknown. A second construction attains degrees $3,5,9,17,\ldots$ with the maximum possible number of outputs in every sufficiently large even input dimension for each degree. Degree four remains undecided here.

**Problem 4.31 also has an affirmative answer.** Two homogeneous cubic functions on ten variables and their sum are all bent. Such pairs exist in every larger even input dimension. The [48-input quintic certificate](Homogeneous-bent/verify24.py) gives 24 outputs, attaining Nyberg’s bound.

## A non-extendable bent function in eight variables

[**Two-page proof of Polujan’s Problem 2.16**](Bent-extensions/nonextendable.pdf) · [Examples and reproducible checks](Bent-extensions/) · [Quadratic case, Problem 2.17](Bent-extensions/reduction.md)

**Problem 2.16 has an affirmative answer in the smallest possible input dimension.** A cubic (8,3)-bent function admits no Boolean fourth coordinate of any degree. Thus a bent map can stop one output short of the dimension bound. Its binary [256,12,120] code has covering radius at most 119. The proof reduces the obstruction to eleven equations whose sum is a contradiction.

**Problem 2.17 remains open.** [Every quadratic (8,3)-bent map extends quadratically](Bent-extensions/eight-inputs.md), so degree three is minimal for a non-extendable example on eight inputs. [Two quadratic outputs always extend](Bent-extensions/two-output.md) when the dimension bound permits. For [one quadratic (14,6)-bent map](Bent-extensions/quadratic14.md), any extending bit would have to be cubic. It would [remain cubic on every affine hyperplane](Bent-extensions/factor.md) and satisfy a [sevenfold symmetry constraint](Bent-extensions/orbit.md). Its [cubic part must use at least eight independent linear coordinates](Bent-extensions/support.md). The general cubic case remains unresolved.

## Vanishing flats determine the EA class of every binary vectorial bent function

[**Proofs of Polujan's Problems 3.65 and 3.69 (PDF)**](Vanishing-flats/vanishing-flats.pdf) · [Examples, references and verification](Vanishing-flats/)

**Problem 3.65 holds in every even dimension.** Four-point dependencies generate the full dual graph code. Thus the vanishing-flat design determines the extended-affine class, even in cases where the [graph development](Polujan-Pott/ten-input/ten.pdf) loses this information.

**Problem 3.69 has answers yes and no, respectively.** A concrete 16-point design illustrates the known existence result of Guo and Shen. For every even $n\ge6$, a quadratic bent function has a subdesign with exactly the parameters of a two-output extension that no two-output map can realize, even after relabeling. The proof also gives an exact test for a proposed subdesign. The underlying function in these examples does extend.

## An abnormal cubic bent function in 58 variables

[**Problem 5.2 · LNCS PDF**](Cubic-bent/problem-5.2-lncs.pdf) · [One-page PDF](Cubic-bent/problem-5.2.pdf) · [Both constructions](Cubic-bent/reproduce.pdf) · [Full proofs](Cubic-bent/polujan-pott.pdf) · [Coefficients and verification](Cubic-bent/) · [Literature comparison](Cubic-bent/LITERATURE.md)

**Problem 5.2 has an affirmative answer.** The explicit 58-variable cubic bent function is **non-weakly normal**. It restricts to degree at least two on every 29-dimensional affine flat, excluding even constant restrictions. This answers [Polujan and Pott’s cubic question](https://arxiv.org/pdf/1908.11271v5#page=18), also raised by [Gillot, Langevin and Polujan](https://arxiv.org/pdf/2504.21779#page=21). A known extension gives examples in every even dimension from 58 onward. A separate counting argument proves existence in 114 variables without computation.

**Problem 5.1 has prior art.** [Zhang et al.](https://askcryp.to/t/18965) reported a solution and indecomposability in 2022. The alternative construction here works in every even dimension from 10 onward. No extended affine change turns its 12-variable example into a classical indirect sum of bent functions. The [proof](Cubic-bent/polujan-pott.pdf#page=11) and [reproducible test](Cubic-bent/indirect12.py) distinguish it from that construction method.

These AI-assisted drafts have not been peer reviewed. The literature search found no earlier cubic example for 5.2. The minimum dimension remains undetermined here.

## Counterexamples to Nagy’s Problem 1 for vectorial bent functions

**For every output dimension $m\ge 10$, there is a vectorial bent function farther from every affine map than the Liu–Mesnager–Chen conjecture allows.** [Nagy’s Theorem 18](https://doi.org/10.1007/s12095-025-00808-4) already disproved the unrestricted conjecture. The [follow-up paper](bent-case/bent-counterexample.pdf) disproves the equality in his Equation (5) for the bent case, including a quadratic example with 20 inputs and 10 outputs.

The conjectured equality requires a single affine map to approximate all nonzero Boolean components optimally at once. In the 20-input example, every affine map falls short on at least seven components. It can agree on **at most 2,033 inputs**, while the conjecture requires **2,047**.

[Read the proof](bent-case/bent-counterexample.pdf) · [Constructions and scope](bent-case/) · [Lean arithmetic certificate](bent-case/Certificate.lean) · [Python verification](bent-case/verify.py)

The [small-dimension results](problem1/) establish equality for bent functions with one, two or three output bits. The cases $4\le m\le9$ remain unresolved in these notes.

## Polujan–Pott Problems V.1 and V.2

[One-page overview](Polujan-Pott/overview.pdf) · [Five research notes in one PDF](Polujan-Pott/Polujan-Pott.pdf) · [Proofs, source files and verification](Polujan-Pott/)

**V.1 has a positive answer on ten inputs with two outputs.** The [two quartic bent functions](Polujan-Pott/ten-input/ten.pdf) have isomorphic graph developments but belong to different extended-affine (EA) classes. Examples exist for every even input dimension from ten onward. The minimum is either eight or ten.

The [quadratic classification](Polujan-Pott/quadratic-dimensions.pdf) gives exact existence conditions whenever at least one map is quadratic. The smallest pair of two quadratics has twelve inputs and three outputs. The maps are affine on 25 and 9 six-dimensional linear subspaces respectively.

**V.2 concerns Boolean support designs.** [Wu, Wang and Hyun](https://arxiv.org/abs/2609.13968) disproved the conjecture. The [classification through twenty inputs](Polujan-Pott/boolean/boolean-classes.pdf) gives **1, 1, 2 and 5** EA classes of counterexamples on 14, 16, 18 and 20 inputs, respectively.

These AI-assisted research drafts have not been peer reviewed. They make no claim of publication priority.

## Pott et al., Question 5

**The sharp maximum component nonlinearity on ten inputs is 384.** The bound holds for every ten-bit to ten-bit map with 992 bent components, including non-plateaued maps. The map $(x,y)\mapsto(xy,y^3)$ over $\mathbb F_{32}$ attains it. The eight-input result is conditional.

[Ten-input proof (PDF)](Pott-Question-5/ten.pdf) · [Proofs, eight-input results and verification](Pott-Question-5/)

## The Stănică–Maitra conjecture

**Computer-assisted proof in fourteen variables.** Every homogeneous rotation-symmetric Boolean bent function on fourteen variables is quadratic. There are exactly **56** in a fixed cyclic coordinate order. The two new searches exclude the 48 families with a bent six-variable quotient and the 12 families with absolute sign sum 40. All 5,763 final quartics fail at one of four Walsh frequencies. The general conjecture remains open here.

[Proof (PDF)](Stanica-Maitra/fourteen-search.pdf) · [Results and supporting arguments](Stanica-Maitra/) · [Reproduction and short checks](Stanica-Maitra/rotation/search.md)

## Nonlinearity recurrences and the Reed–Muller relative covering radius

**Two recurrence counterexamples have short proofs.** For cyclic monomials the Castro–Medina–Stănică nonlinearity recurrence fails infinitely often in every degree $k\ge 2$. The Yang–Hong–Xu exponential sum recurrence fails over every field of order greater than two.

**The proposed relative radius of $RM(5,9)$ inside $RM(6,9)$ is 32.** A computer-assisted proof gives a weight-32 representative and excludes smaller supports by a parity test on 724 projected configurations. The upper bound uses the Brier–Langevin classification.

[Proofs (PDF)](Recurrences-and-radius/proofs.pdf) · [Reproduction guide](Recurrences-and-radius/) · [Python checker](Recurrences-and-radius/certificate/run.py) · [Expected output](Recurrences-and-radius/certificate/checked.txt)

## Balanced nonlinearity and rotation symmetry

**Two sharp results for Dobbertin’s conjecture in twelve variables.** The maximum balanced nonlinearity is **2008** at degree at most eight and **2010** for changes to a quadratic bent function confined to a nine-dimensional affine flat. The unrestricted case remains open in these notes.

**Current Dobbertin results.** At weight 704 the [degree-nine classification](Dobbertin12/degree11/progress704.md) gives 692 affine classes. The [ten-coordinate exclusion](Dobbertin12/degree11/progress704.md#the-127-new-exclusions) raises the total excluded to **663**, leaving [29 open](Dobbertin12/degree11/remaining704.txt). All 29 have cubic parts of full dimension eleven. [Explicit balanced functions](Dobbertin12/degree11/lift704.md) realize all 692 residues with larger Walsh peaks. The [computer-assisted proof at weight 688](Dobbertin12/degree11/progress688.md) excludes all 89 affine classes in degree nine. The remaining 32 candidate residue weights are the multiples of eight from 704 through 952. [Further exclusions](Dobbertin12/degree11/progress688.md#what-extends-to-other-weights) cover families across multiple weights. In degree eleven the balanced correction weight is at least 588 and the biased weight at least 584. The unrestricted conjecture remains open.

**Further exclusions for Dobbertin’s conjecture.** At the target nonlinearity of at least 2012, all 65 cubic residue classes at weight 640 in degree nine and all 17 quartic correction classes at weight 576 in degree eleven fail necessary Walsh conditions. The [two-page summary](Dobbertin12/Progress640.pdf) gives the new bounds. The [proof guide](Dobbertin12/degree11/progress640.md) links the classifications, calculations, and remaining cases. See the [research archive](Dobbertin12/) for prior reductions and the corrected balanced calculation at weight 532. The [next stage](Dobbertin12/degree11/progress648.md) excludes weight 648 in degree nine and the fixed-radical weights 584 and 592 in degree eleven, classifies the weights 656, 580, and 584, and lists the cases that remain open there.

For $RM(1,11)$, the notes bound the number of zeros by 88 when the Walsh peak is at most 48 and the even values of $W/16$ form an eight-flat. For the Stănică–Maitra conjecture, the notes cover all power-of-two dimensions in the completed Maiorana–McFarland class and exclude odd degrees in additional families of dimensions.

[Six proofs (PDF)](Balanced-nonlinearity/followup.pdf) · [Results and source](Balanced-nonlinearity/) · [Python checks](Balanced-nonlinearity/check.py) · [Expected output](Balanced-nonlinearity/checks.txt)

## Cubic examples for $RM(2,13)$ and $RM(2,14)$

Two cubic Boolean functions have exact distances **3,696** and **7,488** from the corresponding second-order Reed–Muller codes. These distances give lower bounds on the covering radii. The paper gives direct proofs and a separate computational verification.

[Paper (PDF)](RM2-13-14/note/RM2-13-14.pdf) · [Source and truth tables](RM2-13-14/) · [Distance certificate](RM2-13-14/certificate/)

## The covering radius of $RM(1,13)$ is 4048

**Four explicit thirteen-variable Boolean functions attain nonlinearity 4048.** Each has exactly 7168 nearest affine words. Two come from adjoining a two-bit quadratic to the eleven-variable examples below. Changing 32 positions in either gives an optimum with no affine derivative in any nonzero direction.

[Two-page proof (PDF)](RM13/radius.pdf) · [Truth tables and reproduction guide](RM13/) · [Independent checks](RM13/AUDIT.md) · [Research supplement (PDF)](RM13/supplement.pdf)

The upper bound was also obtained in [Theorem 1 of iis:2611.00012](https://isitsolved.com/journal/2611.00012/improved-upper-bounds-on-the-covering-radius-of-rm-1-n-for). The supplement classifies all optimal words within 48 changes of the two direct sums, gives a lower bound of $3.87\cdot10^{32}$ extended-affine classes and proves that every optimum has Walsh coefficients divisible by eight.

Run `python3 -B RM13/verify.py` from the repository root to check all four words. The AI-assisted drafts have not been peer reviewed and make no priority claim.

## The covering radius of $RM(1,11)$ is 1000

**Two explicit eleven-variable Boolean functions attain nonlinearity 1000.** Each truth table is at least 1000 bits away from every affine word. Exactly 1792 of the 4096 affine words achieve that distance. The first page of the proof gives a complete example, a Python check and the matching upper bound. The next two pages give a geometric verification in the projective plane over $\mathbb F_8$.

[Three-page proof (PDF)](RM11-1000/radius.pdf) · [Standalone Python checker](RM11-1000/verify.py) · [Both truth tables and reproduction guide](RM11-1000/) · [Independent checks](RM11-1000/AUDIT.md) · [Research supplement (PDF)](RM11-1000/supplement.pdf)

To check the example from the repository root, run `python3 RM11-1000/verify.py` with Python 3.10 or newer. Only the standard library is needed. These AI-assisted research drafts have not been peer reviewed. No priority claim is made.

### Earlier bounds on RM(1,11)

The first draft gave the interval 996 through 1000. At nonlinearity 1000, every ten-dimensional frequency flat containing only Walsh magnitudes 16 and 48 must contain at least 32 coefficients of magnitude 16. In the eight-flat case this improves the preceding zero count from 88 to 80. The draft also gives exact lower bounds on the number of changes needed to improve the Kavut–Yücel example.

[Research draft (PDF)](RM11/rm11.pdf) · [Proofs and reproduction guide](RM11/) · [Verification script](RM11/run.sh) · [Expected output](RM11/checks.txt)

### RM(1,11) revisited

The follow-up lowers the eight-flat zero bound to **74** and reduces the sixteen-point case at 32 small coefficients to **19 configurations**. A separate argument counts more than $6\cdot10^{22}$ extended-affine classes of nonlinearity 996. The follow-up predates the optimal examples above.

[Follow-up (PDF)](RM11-next/next.pdf) · [Proofs and search records](RM11-next/) · [Switched 996 example](RM11-next/search/switched-996.txt) · [Verification transcript](RM11-next/checks.txt)

### RM(1,11) and the 36-point bound

The third draft gives computer-assisted exclusions for **all 19 remaining sixteen-point configurations and the fourteen-point case** at 32. At nonlinearity 1000, every ten-flat carrying only Walsh magnitudes 16 and 48 must have at least **36** coefficients of magnitude 16. In the eight-flat branch this requires at least 63 small coefficients and at most 66 zeros. A separate search gives a word at 996 with no nonzero affine derivative.

[Research draft (PDF)](RM11-third/third.pdf) · [Proofs and reproducibility guide](RM11-third/) · [996 truth table](RM11-third/search/word996.hex) · [Direct checker](RM11-third/search/direct.py) · [Verification transcript](RM11-third/checks.txt)

## Other results

- **[Affine agreement in small dimensions](problem1/)** · Nagy's Problem 1. Six inputs are minimal for a counterexample when the output dimension is unrestricted. The note proves the conjecture for two outputs and equality for three-output vectorial bent maps. [Paper](problem1/nagy-problem-1.pdf) · [Lean certificate](problem1/Certificate.lean)
- **[Distance to affine maps is not CCZ-invariant](nagy/)** · Nagy's Problem 2. Includes a minimal four-input counterexample, a sharp asymptotic bound, Lean proofs of both examples and exhaustive checks. [Paper](nagy/affine-distance.pdf)
- **[Bent functions with isomorphic translation designs](bent-designs.pdf)** · The original Polujan–Pott note gives a twelve-input pair and the Boolean dimension bound. The results and reproduction instructions follow below.

---

## Bent functions with isomorphic translation designs

[Research note (PDF)](bent-designs.pdf) · [LaTeX source](bent-designs.tex) · [Verifier](verify.py) · [Expected output](checks.txt)

This note addresses [Polujan and Pott, Section V](https://arxiv.org/abs/2003.12308). The two questions concern different incidence structures. V.1 uses translates of the **graph** of a vectorial function. V.2 uses translates of the **support** of a Boolean function.

### V.1 • A vectorial example and a sharp bound

For $x,y$ in $K^3$ with $K=\mathbb F_{2^m}$ and $m\ge 2$, take

$$
Q(x,y)=x\cdot y, \qquad F(x,y)=x\cdot y+y_1y_2y_3.
$$

Both maps are bent. Their binary algebraic degrees are two and three, so they are extended-affine inequivalent. The permutation

$$
\phi(x,y)=(x+(y_2y_3,y_1y_3,y_1y_2),y)
$$

satisfies $F(u+v)=Q(\phi(u)+\phi(v))$ over the whole output field. Applying $(u,z)\mapsto(\phi(u),z)$ to both points and block labels gives an isomorphism of graph developments. This answers V.1 affirmatively.

**Theorem 1.** If an $m$-output bent function on $n$ binary inputs has degree $d\ge 3$ and its graph development is isomorphic to that of a quadratic bent map, then

$$
n\ge m(2^d-2).
$$

Section 2 attains equality for every such degree and output dimension. The factor $m$ comes from proving independence of differences across all output coordinates inside one shared row space. The smallest quadratic versus nonquadratic vectorial example has $(n,m)=(12,2)$. The [follow-up notes](Polujan-Pott/) show that a smaller pair must have two nonquadratic maps and give such a pair on ten inputs.

### V.2 • The smallest Boolean counterexample

The Boolean partition family of [Wu, Wang and Hyun](https://arxiv.org/abs/2609.13968) already disproves the necessity direction of V.2. Section 2 gives a direct proof by counting two-colorings of partition blocks.

**Theorem 2.** For a Boolean bent function of degree $d$ on $n\ge 6$ bits with a 2-transitive support development, $n\ge 2^d-2$. In degree at most three the function has the proposed form up to EA equivalence. At equality the partition function is unique up to an affine input permutation and output complementation. Consequently the first possible counterexample has **14 variables and degree four**.

### What was known?

- [Edel and Pott, Example 1](https://doi.org/10.1007/978-3-642-10868-6_23), as quoted in [Polujan and Pott, Example III.6](https://arxiv.org/abs/2003.12308), give the Boolean cubic pair. [Wu, Wang and Hyun, Lemma III.1(iii)](https://arxiv.org/abs/2609.13968) give the scalar shear. The application here uses the same identity over an extension field to relabel every component simultaneously.
- Wu, Wang and Hyun also give the Boolean family and its permutation, and prove the dimension and equality statement for the auxiliary algebra in Theorem IV.2.
- [Hyun, Kwon, Wang and Wu, Section IV](https://arxiv.org/abs/2605.24355) discuss minimal rank and the special family $x\cdot y+g(y)$. [Obuchi, Theorem 1 and Proposition 5](https://github.com/ObuchiYuki/bent-translation-designs/blob/main/PROOF.md) give the symplectic characterization of minimal-rank Boolean translation designs and membership in the completed Maiorana–McFarland class.

The original note focuses on the **sharp vectorial bound** and the **classification of the Boolean functions at equality**. The latter requires identifying the translation subgroup and evaluation functional after determining the algebra. Section 8 details the overlap. This AI-assisted research note has not been peer reviewed. No claim of priority is made.

### Reproduce the checks

Use Python 3.10 or later with NumPy. From the repository root run

```sh
python -m pip install numpy
python verify.py
```

The program checks permutations, algebraic degrees, Walsh spectra, binary ranks and the incidence identity for every ordered input pair. Compare its output with [checks.txt](checks.txt).

| Example | Degrees | Absolute Walsh magnitude | Rank tested | Ordered input pairs |
|---|---|---:|---|---:|
| Vectorial, 12 bits | 2 and 3 | 64 | Stacked polar matrix, 12 | 16,777,216 |
| Boolean, 14 bits | 2 and 4 | 128 | Support incidence matrix, 16 | 268,435,456 |

The computations verify these two examples. The general bounds and uniqueness argument rely on the proofs.

To build the PDF with a LaTeX distribution, run `pdflatex -halt-on-error bent-designs.tex`.
