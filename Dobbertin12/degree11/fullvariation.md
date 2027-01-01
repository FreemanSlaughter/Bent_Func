# Excluding weight 1024 at polar rank eight

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../FullVariation.pdf) · [Verification script](verify_full.sh) · [Log](full_checks.txt) · [Profiles at that stage](open1088.csv) · [Subsequent exclusion](rank8complete.md)

**Proposed theorem.** Suppose f on twelve bits is balanced, has algebraic degree eleven and has nonlinearity at least 2012. Let W be its unnormalized Walsh transform. On the kernel of the linear form W/4 modulo two, put T=W/8 modulo two. If the polar of T has rank eight, then **T must have weight 1088**. The common linear part of the two internal alternating matrices has rank one, and the matrix of F attains zero.

This is a computer-assisted proof draft. It depends on the [earlier reductions](guide8.md) and the [line and plane exclusions](determinant.md). The new step is the entire full-variation case at weight 1024. This leaves four [rank and weight pairs](allranks.md) in degree eleven. The other three are at rank ten. The [degree-nine and degree-ten branches](frontier.md) remain open here. The argument neither constructs a function attaining 2012 nor rules out all such functions.

## Coverage

The earlier work reduces the weight-1024 problem to three independent matrix directions. Fixing their values leaves five residual coordinates. Write Q for the restriction of the eight-dimensional nonsingular index polar to this five-space. Its radical has dimension at most three, so its rank is two or four. The [shared coefficient calculation](detthree1024.md) reduces 7049 ordered assignments to 74 in 21 symmetry classes. Number the [21 rows](open1024.csv) from one, excluding the header. We preserve the original filename as input to the checkers.

| Rank of Q | Rows | Count | Exclusion |
| ---: | --- | ---: | --- |
| 4 | 18–21 | 4 | [Weight of J](fullj.md) |
| 2 | 1, 4–6, 9 | 5 | [Weight of J](fullj.md) |
| 2 | 2–3 | 2 | [Graph label and cubic parts](full4_S.md) |
| 2 | 7–8 | 2 | [Projected slope changes](fullaff.md) |
| 2 | 10–16 | 7 | [Coupled slopes](fulljoint.md) |
| 2 | 17 | 1 | [Affine restriction of the radical bit](fulljoint.md#row-17-forces-a-six-flat) |

The first argument changes the basis of the three internal bits for J alone, including the graph coordinate. This preserves weight. It gives wt(J)/8 ≥ 74 for the four rank-four representatives. Putting the bound into the previous comparison excludes all four. At rank two we also use the fact that the residual slopes of corresponding labels in F and J have the same changes across classes, even when the origins differ.

In the last row 64 slope assignments reach the paired test. They leave at most 936 units. One nonzero inactive discrepancy would cost at least 1008, so the entire discrepancy vanishes. Cancellation of its fourth part forces a sign to be affine on a six-flat. The resulting frequency bound costs at least 2240. It replaces the error estimate, so the two costs are never added.

## Reproduction and scope

Run the following in this directory with Bash, GNU C++17 and Python 3.10 or later. Keep assertions enabled.

    bash verify_full.sh > /tmp/full-variation.log
    diff -u full_checks.txt /tmp/full-variation.log

The script regenerates the 21-row input from the earlier C++ comparison and checks it against the CSV. It runs [the J bounds](check_fullj.py), [graph label](check_full4_S.cpp), [projected slopes](check_fullaff.py), [joint enumeration](check_fulljoint.cpp) and [quartic test](check_fulllast.py). The two Python drivers for J and projected slopes reuse the previous C++ implementation. The last test computes algebraic normal forms from truth tables independently of the joint checker. Entries marked as surviving refer to that stage only. The user of these checks must still verify the mathematical bounds and reductions. The scripts do not enumerate twelve-variable functions.

The [subsequent exclusion](rank8complete.md) covers all 51 profiles at weight 1088.
