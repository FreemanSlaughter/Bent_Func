# Excluding the last 51 profiles at polar rank eight

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../RankEightComplete.pdf) · [Input profiles](open1088.csv) · [Verification script](verify_lines.sh) · [Log](lines_checks.txt)

## Proposed theorem

Suppose a balanced Boolean function f on twelve variables has degree eleven and nonlinearity at least 2012. Let W_f be its unnormalized Walsh transform. On the eleven-dimensional kernel of W_f/4 modulo two, put T=W_f/8 modulo two. Then **the polar of T cannot have rank eight**. With the earlier exclusions, its rank must be ten and its weight must be 992, 1024 or 1056.

This is a computer-assisted proof draft for independent mathematical review. It leaves the three [rank-ten possibilities](allranks.md), degree nine with [cubic odd phase](frontier.md) and parts of degree ten open. The argument imposes no symmetry on f. The weights used to distinguish rank-eight cases are weights of T. The original function has weight 2048 throughout.

For the subsequent rank-ten restrictions and the new minimum w≥532, see the [rank-ten proof guide](ten.md).

## Proof and dependencies

By the [earlier rank-eight reductions](guide8.md), the [line and plane comparisons](determinant.md) and the [last weight-1024 exclusion](fullvariation.md), only weight 1088 on a matrix line needs consideration. Use the [normalization](allranks.md) and the [line comparison](detline1088.md). In particular X,Z denote the normalized even and odd halves of W_f/4, and

    F=(X−2T)/4 mod 2,       J=(Z−(−1)^T)/4 mod 2.

Take eight index coordinates (t,y) and three internal coordinates u,v,w in the radical of T. The line has the form

    F = tuv + Uu + Vv + λw + A,
    J = u((t+c)v + εw) + U′u + V′v + λ′w + B.

Here ε=0 means the internal quadratic matrix of J attains zero. The corresponding labels are quadratic or lower and differ by affine functions. Write W,P,R for the polars of λ,V,U on the seven y bits and Q for the rank-six polar of T there. Code a polar I by the two half-ranks of I and I+Q. Write h for the dimension of the span of W,P,R. Thus W of type 03 is zero, and W of type 30 equals Q.

The [finite comparison](check_detline1088.cpp) leaves the following cases. Each number of profiles is counted after projection. Each number of rows is counted before projection and after ordering the masks. The individual proofs also consider compatible scalar extensions whenever these matter. None of these counts enumerates Boolean functions. IDs are one-based data row numbers in [the input CSV](open1088.csv), excluding its header.

| J matrix | W type | Additional condition | Profiles | Rows | IDs | Exclusion |
| --- | --- | --- | ---: | ---: | --- | --- |
| Reaches zero | 03 | h=1 | 3 | 9 | 1, 2, 13 | [Graph restrictions](line03one.md) |
| Reaches zero | 03 | h=2, P of type 12 or 21 | 9 | 33 | 5, 6, 8, 15–18, 20, 21 | [Discrete frequencies and shared derivatives](line03.md) |
| Reaches zero | 03 | h=2, P of type 13 or 22 | 3 | 3 | 7, 19, 22 | [Two remaining triples](line03tail.md) |
| Reaches zero | 21 | All | 1 | 1 | 3 | [Avoiding hyperplanes](line21.md) |
| Reaches zero | 30 | h≤2 | 8 | 17 | 4, 9–11, 14, 23–25 | [Graph restrictions and signs](line30.md) |
| Reaches zero | 30 | h=3 | 3 | 7 | 12, 26, 27 | [Paired sign test](linerad1088.md) |
| Misses zero | 03 | All | 1 | 1 | 28 | [Forced affine radical](linerad1088.md) |
| Misses zero | 21 | All | 6 | 7 | 29–31, 41–43 | [Avoiding hyperplanes](line21.md) |
| Misses zero | 30 | All | 17 | 19 | 32–40, 44–51 | [Triangle differences](linerad1088.md) |
| **Total** | | | **51** | **97** | | |

The [coverage check](check_line_coverage.py) recovers every row of the input CSV, including the number of ordered rows and the minimum cost. It checks that the table assigns each ordered row once, and that no projection straddles two cases. The first six rows cover 27 profiles and 70 ordered rows. The last three cover 24 and 27. The linked proofs exclude every case, giving the theorem.

## Reading the inequalities

The [Parseval comparison](mv8.md) gives a ceiling of 3264 units. The [parity bounds](gram8.md) and [transfer identity](detline1088.md) provide the common estimates. On the paired half t=1 the discrepancy D=A+UV on w=0 transfers to E=D+TH, where H is quadratic or lower with polar S+P+R. Here S is the polar of the mixed uv correction in X. Writing Γ for divided square, the fourth part of E is

    Γ(Q)+PR+Q(S+P+R).

This ties the inactive discrepancy to a mixed parity on active cells. When combining charges, a fixed inactive error can cover several tests. The proofs use disjoint supports, replace earlier estimates, or subtract the maximum possible overlap. For instance the final type (22,22,30) comparison in [the two remaining triples](line03tail.md) counts triangle edges only outside the discrepancy supports. It forces 204 additional units with 200 available. The [type-21 proof](line21.md) works for either offset and forces 48 with at most 24 available.

## Reproduction

From the project directory run the following with Bash, g++ supporting C++17 and Python 3.10 or later.

    bash degree11/verify_lines.sh > /tmp/dobbertin-lines.txt
    diff -u degree11/lines_checks.txt /tmp/dobbertin-lines.txt

The script regenerates the exterior product tables and the ordered weight-1088 line rows. It compares those rows with the saved [determinant log](determinant_checks.txt), checks both projections, [tests the identities and selected numerical bounds](check_line_identities.py) and runs the six new case calculations. Several checkers instrument the earlier C++ source to expose the data before minimization. Preserve that source alongside them. The finite checks establish the counts, case data and listed computational bounds. They rely on the mathematical implications in the text. Earlier exclusions have their own scripts in the [project guide](../README.md).
