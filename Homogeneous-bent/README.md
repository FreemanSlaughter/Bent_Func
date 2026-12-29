# Homogeneous vectorial bent functions of unbounded degree

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[**One-page answer to Problem 4.6**](problem-4.6.pdf) · [Full proofs](homogeneous-bent.pdf) · [Literature and provenance](LITERATURE.md) · [Verification output](checks.txt)

**Homogeneous bent functions have unbounded degree.** The explicit quintic on 22 inputs settles the existence question above degree three. The general construction attains Nyberg’s bound of $k$ outputs on $2k$ inputs. Each nonzero binary linear combination of the outputs is itself homogeneous bent of the specified degree.

The problems are from [Alexandr Polujan’s 2021 dissertation](https://doi.org/10.25673/37956), pp. 107 and 123. These research drafts await peer review.

| Question | Answer | Where to look |
| --- | --- | --- |
| **4.31** Can a nonquadratic homogeneous vectorial bent map exist? | Yes. Two cubic outputs on every even number of inputs from 10 onward, and $k$ outputs on $2k$ inputs for every $k\ge9$. | Theorem 2 |
| **4.6** Can a homogeneous bent function have degree at least four? | Yes. A quintic on 22 inputs from an 11-point design. | Theorem 3 |
| Can the degree grow without bound? | Yes. For each power of two $e\ge2$, degree $e+1$ occurs with $k$ outputs on $2k$ inputs for $k=(2e)^3$ and for every $k\ge32e^3$. | Theorem 4 |
| Can a quintic have 24 outputs on 48 inputs? | Yes. The [coefficient file](v24.txt) specifies all 24 coordinate functions. | Proposition 7 |
| Which degrees above two are possible with an affine Maiorana–McFarland permutation, allowing EA equivalence? | Exactly 3, 5, 9, 17, … as dimension varies. | Theorem 5 |

The **22-input example** is given in full by equation (3). The small examples and the unbounded family have proofs independent of the computational certificates. The existence of a homogeneous quartic remains open in this work. Within the completed Maiorana–McFarland class it would need a cubic permutation.

## The 22-variable example

Index the coordinates of $x,b$ by $U=\mathbb Z/11\mathbb Z$. Let $B_j=j+\{0,1,2,4,5,7\}$, let $C_j=U\setminus B_j$, and form binary matrices $Z,M$ with the respective incidence vectors as columns. Write $y=x+Zb$ and let $\sigma_5(A)$ be the sum of the products of five distinct $y$ coordinates from $A$, once per five-element subset. Then

$$
f(x,b)=\sigma_5(U)+\sum_{j\in U}\big(\sigma_5(B_j)+\sigma_5(C_j)\big)+y^T M b .
$$

The design makes $M$ invertible. The pairing cancels every term below degree five upon expansion in the original variables. Two independent implementations count 22,176 quintic monomials and agree on the Walsh spectrum over all 4,194,304 frequencies.

## Reproduce the checks

Run from this directory with Python 3.10 or newer. Only the last Python script needs NumPy (1.22 or newer).

```sh
python3 verify.py
python3 verify24.py
python3 rank48.py
python3 spectrum.py
```

* `verify.py` checks the small cubic examples, the nine ranks used to reach the maximum cubic output dimension, the design solution, all 9,109 evaluations of weight below five, and sample parameters of the general construction.
* `verify24.py` verifies the 48-input, 24-output coefficient list `v24.txt` and the field polynomial. The file contains 42,504 hexadecimal words in increasing order of weight-five input masks on 24 coordinates. Bit positions start at zero. See Proposition 7.
* `rank48.py` proves the stronger fact below by finite binary row reduction, independently of that list.
* `spectrum.py` computes all ANF coefficients and all Walsh coefficients directly from the small formulas. It uses integer transforms. For the quintic there are 22,176 monomials, all of degree five. Every Walsh magnitude equals 2,048.

A separate C++17 implementation expands the quintic on 22 inputs before computing the spectrum. It checks the 48-input map in the original variables by evaluating all 24 outputs at each of the 213,053 inputs of weight at most four. This excludes all lower-degree terms because the displayed formula has degree at most five. It also checks the field polynomial by trial division.

~~~sh
g++ -std=c++17 -O3 audit.cpp -o audit
./audit v24.txt
~~~

Compare with [checks.txt](checks.txt). The 48-input bentness proof uses field multiplication. No enumeration of all $2^{48}$ inputs is needed. Run pdfLaTeX twice on [problem-4.6.tex](problem-4.6.tex) or [homogeneous-bent.tex](homogeneous-bent.tex) to rebuild the respective PDF.

## Supplement to Proposition 7

The 24 cyclic columns of Proposition 7 actually permit every binary 24 by 24 pairing matrix. In particular the construction on 48 inputs can be extended to (48r, 24r) for every positive integer r by the block argument of Theorem 2.

Write P for the linear map taking a quintic h in 24 variables to its 24 second contractions. Each is a cubic with 2,024 coefficients. Write Q for the map giving its 24 fourth contractions, with 24 linear coefficients apiece. Each row is indexed by a column and a set T. It sums over all 5-sets containing T whose remaining elements lie in that column. The third contractions vanish whenever P vanishes, as proved on page 3.

There are 48,576 rows of P. For each pair of column indices i ≤ j and each of 24 output positions we obtain a relation among them. For i < j, the two possible orders of second contraction give the same result. For i = j, the iterated second contraction is zero because each removed 4-set appears six times. This gives 7,200 candidate relations. Write R for their coefficient matrix, so RP = 0.

### Why ranks on orbits certify the full ranks

Rotation S by three positions has order eight and acts simultaneously on row and column labels. All orbits here have size eight. For a quintic monomial this follows from its odd size. A contraction row has a distinguished column index, and a relation has a distinguished output position. The three matrices R, P and the vertical stack of P and Q commute with these actions in their respective domains and ranges.

For each matrix take one representative of each row orbit and sum entries over each column orbit. This is the matrix of the restriction to invariant inputs, with invariant outputs read at the representative positions. Its rank r gives a lower bound 8r on full rank. Indeed, write N = I + S. Then N⁸ = 0 and N⁷ is the sum of all eight shifts. Since the input orbits are free, every invariant input is of the form N⁷v. Choose inputs v for which the corresponding images N⁷w are independent, where w denotes the image of v. The vectors Nʲw for all those choices and 0 ≤ j ≤ 7 are independent. In any proposed nontrivial relation, take the smallest occurring exponent j and apply N to the power 7−j to obtain a contradiction.

| Matrix | Orbit dimensions | Orbit rank | Lower bound on full rank |
| --- | ---: | ---: | ---: |
| R | 900 × 6,072 | 900 | 7,200 |
| P | 6,072 × 5,313 | 5,172 | 41,376 |
| P stacked with Q | 6,144 × 5,313 | 5,244 | 41,952 |

Since RP = 0, the rank of P is at most 48,576 − 7,200 = 41,376. Appending Q adds at most 576. Thus both lower bounds are exact. The rank of Q on the kernel of P equals their difference, 576, which is the full target dimension. This proves the assertion without using the supplied coefficient list.
