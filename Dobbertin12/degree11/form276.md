# The two ten-bit quartics at weight 276

Suppose B has degree four on ten bits and its fourth part is the exterior divided square of a nonsingular alternating form. There are **exactly two affine classes of weight 276** under identifications preserving this form. These give all the models for weight 552 on eleven bits when J ignores the radical coordinate.

Split the ten bits into u,v,w,y of dimensions 4,2,2,2 in this order. For a block a let p(a)=⌈wt(a)/2⌉. Use integer arithmetic for m and binary arithmetic for P.

| Model | m | P |
|---|---|---|
|1|−p(u)+p(v)+p(w)+p(y)|[v=00]·(x₇+x₁₀)|
|2|p(u)+p(v)+p(w)+p(y)−2|0|

In both cases put

    B=[m≡0 or 3 mod 4]+P,     q=m mod 2.

The polar of q has all ones off the diagonal within blocks and zero elsewhere. It is its own inverse. Both [models](model276.hpp) have weight 276 by direct summation. Their fourth part is as stated by the [block calculation](form10.md) since P is cubic or lower.

## Ordinary affine equivalence

These are also two distinct classes under arbitrary invertible affine changes of input. The fourth part determines the alternating form Q. Indeed, contracting Γ(Q) against any two vectors a,b gives the two-form

    Q(a,b) Q + Q(a,·) ∧ Q(b,·).

This follows by expanding the divided square on the four arguments. Its rank is at most two for Q(a,b)=0 and at least 10−2=8 for Q(a,b)=1. Thus the fourth part recovers every pairing. The same argument works in eleven variables with the radical included. Any affine identification there must carry the radical to the radical and induce a ten-variable identification on the quotient. The signed-transform distinction below therefore applies in both dimensions.

## Complete scan

Apply the [symplectic splitting](quartic10.md) on ten bits with upper bound 276. A splitting with a section of weight at most 62 exists. Otherwise all sections have weight at least 66 by the congruence modulo four. Every hyperplane, being a union of two sections, then weighs between 132 and 144. Thus the absolute nonconstant Walsh coefficients of the sign of B are at most 24. This contradicts 4·276·748>1023·24² by Parseval.

The [checker](check_form276.cpp) repeats the four-section scan at [weight 272](form272.md) with this bound. In nondecreasing weight order the first section weighs at most 62. If the least available weight in the parameter set is l, the third weighs at most (276−2l)/2. The first three determine the polar of the fourth and both constant choices are tested. There are 11949188 and 557220 records in models 1 and 2 respectively, including repetitions.

## Matching each record exactly

Write D for the unnormalized Walsh transform of B times the sign of q, multiplied on the transform side by the sign of the Walsh transform of the sign of q. By [signed inversion](form10.md) it suffices to match all 1024 entries of D after an affine change preserving the inverse polar. The maximum D is 64 in model 1 and 112 in model 2, so they are distinct.

The checker works in the paired coordinates of the section scan. The following choices use differences from an affine origin and the pairing of covectors by the inverse polar.

* In model 1 choose the unique position of value 64 as origin. Take four of the five positions of value −80 and two of the three positions of value 40 for the first six columns. Use the two positions of value −40 for columns seven and ten. Among the four positions of value −56 take one pairing to one with the seventh column for column eight and one pairing to zero with it for column nine.
* In model 2 the unique position of value −32 is the origin. Use four of the five positions of value 112 as the first four columns. Partition the nine positions of value −88 into three groups, putting two positions together when their difference vectors from the origin pair to one. Use two members of each group for the remaining three pairs of columns.

The program verifies the full pairing matrix and every signed-transform entry against a direct transform of the proposed model. The pairing matrix guarantees an invertible basis. Consequently no sufficiency claim about histograms or uniqueness of the chosen columns is needed.

Compile the checker with GNU C++17 and optimization, with assertions enabled, alongside check_quartic8.cpp and model276.hpp.
