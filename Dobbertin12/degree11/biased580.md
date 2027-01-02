# Biased parity at weight 580: setup only

> **Update.** The [completed comparison](b580.md) uses the templates below and excludes both biased cases in each class.

**Status.** The values t=992 and t=1056 are **open** for both classes of [the classification at 580](vary580.md). Nothing below excludes a case. This note records the facts that a comparison on the lines of [the biased argument at 572](b572.md) would start from. The [checker](check_biased580.py) verifies them.

## Ranks and budget

In both classes the polars of q₀, L, and q₀+L have ranks 10, 2, and 8. With M=L+ℓ and R=q+M as at 572, the weights n, m, u of q, M, R on the core are therefore

    n=496 or 528,     m=256, 512, or 768,     u=480, 512, or 544.

Classes A and B belong to the family of 572, where the two normals of L pair to one, and not to the orthogonal family of [the varying model at 576](biasedvar576.md). The right side of the paired estimate (1) of 572 depends on the weight only through the charge of 112 for each one of J. At w=580 it becomes

    152n+63232−112·580−16m−96u = 152n−1728−16m−96u,

which is 896 below its value at 572. Its largest values are 23488 at n=496 and 28352 at n=528, both at m=256 and u=480. We have not rederived the estimate for the two classes.

## Templates

Write r=(−1)^q₀ and d=2m₀−3 for the integer lift m₀ of the model, so that d≡r+4B modulo eight. The template of 572 is Z*=(−1)^(q+q₀)(d−4zL), for which (−1)^q Z*≡1+4J modulo eight.

**Class A.** On J=0 the value of (−1)^q Z* is one, except −7 at the five points with z=1 and

    x = e₁,  e₁+e₇,  e₁+e₈,  e₁+e₉,  e₁+e₁₀.

These are the points with L=1 and wt x≤2. On J=1 the values are −3 and 5. This is the situation of 572 with five exceptional points in place of seven.

**Class B.** The same template fails. On J=0 and z=1 it takes the value −7 at 50 points and 9 at 12 points. Take instead

    Z*=(−1)^(q+q₀)(d+4z(−1)^x₁ L).

Its normalized transform is again half-integral, since z(−1)^x₁ L is z L minus twice a product of four affine bits. Now (−1)^q Z* is one on J=0 except −7 at five points, namely z=0, x=0, and z=1 with

    x = e₁+e₂+e₃,  and this plus e₄, e₅, or e₆.

On J=1 the values are −3 and 5. The sign (−1)^x₁ on L is the one found in [the balanced case](balanced580b.md), where the surviving quadruple has H₀=L(q₀+1+x₁). With this template the z difference of X+Z, and hence the formulas for D and K at 572, change and must be rederived.

## What is missing

For class A every later step of 572 must be redone for the labels (x₁, 1+x₂+⋯+x₆): the classification of H of small cost, the level minima on the four sections, the cases m=256 and 768, and [the switching case](b572switch.md) with [its tail](tail572.md) at m=512. The sections are those of [the balanced note](balanced580.md), with B of weights 46, 70, 46, 70. For class B the derivation of the estimate itself has to be repeated with the signed template, and the sections are not of the symmetric type.

## Verification

    python3 check_biased580.py

It runs in about a second.
