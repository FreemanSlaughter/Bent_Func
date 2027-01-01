# Excluding two auxiliary weights in the twelve-variable problem

[Two-page summary](../Progress640.pdf) · [LaTeX](../Progress640.tex) · [Verification](verify_progress640.sh) · [Previous guide](progress624.md)

**Result.** All 65 degree-nine classes at weight 640 and all 17 degree-eleven classes at weight 576 fail necessary Walsh conditions. The weights count entries in two different auxiliary words. They do not measure the weight of the original balanced Boolean function, which is 2048.

A balanced function on twelve bits with nonlinearity at least 2012 would have absolute Walsh peak at most 72. A [construction](../lower_bound.py) attains 2010. The new exclusions narrow the search for a strict improvement. The unrestricted question remains open.

## Degree nine

Use the [degree-nine reduction](models.md). The even and odd halves Y₀,Y₁ of the parity split of Y=W_f/8 give T=Y₀/2 and q=(Y₁−1)/2 modulo two. These words have the same nonzero cubic part. Each level of T meets every hyperplane. At weight 640 let m be the minimum weight of a hyperplane section. Below 256 the [Kasami–Tokura theorem](cubicfactor.md) gives an affine factor or two disjoint triples. A factor gives a zero nine-flat. Each of the other three translates weighs at least m and has degree at most two, so 3m≤640 and m is 128 or 192. The disjoint-triples weight is 224. The new boundary argument covers every larger minimum.

| m | Affine classes | Classification and exclusions |
|---:|---:|---|
|128|19|[Two normal forms and the section arguments](small640.md)|
|192|23|[Polar pairs](pencil640.md) give 17 classes with two sections of weight 192 and six with two of weight 224. The [first 17](medium640.md) leave [376 phase records](hard640.md), all excluded. The [other six](nine640high.md) also fail.|
|224|12|[Two disjoint triples](triples640.md) give [eight smaller cases](smalltriples640.md) and [four further cases](high640.md).|
|256|11|[The second hyperplane cut](boundary640.md) permits equality here. [Section and radical comparisons](high640.md) and [a joint count on three free coordinates](fibres640.md) finish the exclusions.|

The counts are affine classes of T under the indicated preliminary restrictions. A phase cover may have repeated records. Together with the [earlier exclusions](progress624.md) the result gives

    wt T ∈ {648,656,…,1016}.

## Degree eleven

Take the [rank-ten normalization](allranks.md) of W_f/4, with signed halves X,Z. Use T=X/2 mod 2 and J=(Z−(−1)^T)/4 mod 2. Here t=wt T and w=wt J. The latter counts original Walsh magnitudes 12,20,44 or 52. The polar Q of the quadratic T has rank ten and J has fourth part Γ(Q), its divided square. The radical is a line. Whether J is constant along this line is intrinsic since the fourth part determines Q.

* **Fixed radical.** J descends to a ten-bit quartic of weight 288. The [light eight-flat argument and classification](form288.md) give exactly 16 classes. The [biased comparison](biased576.md) excludes both biases. The [balanced case](progress560.md) was already excluded.
* **Varying radical.** There is [one class](vary576.md). With ten bits x, radical coordinate z and elementary symmetric functions σᵢ, take

      J=1+σ₃(x)+σ₄(x)+z x₁(1+x₂+x₃+x₄+x₅+x₆+x₇).

  The two sections weigh 232 and 344. The [balanced comparison](balanced576.md) and [both biased comparisons](biasedvar576.md) exclude it.

| t | Remaining w in steps of four | Fixed radical only, steps of eight |
|---:|---:|---:|
|992|580–948|584–648|
|1024|580–800|none|
|1056|580–984|584–680|

These ranges give necessary conditions. They do not assert existence at any endpoint. The next weights to examine are 648 in degree nine and 580 in degree eleven, with the next fixed-radical weight 584. The [degree-ten cases](progress560.md) are unchanged.

## Verification and scope

Run **bash degree11/verify_progress640.sh** from the Dobbertin12 directory, with GNU C++17, Python 3.10 or later and NumPy 2 or later. Leave assertions enabled. The calculation is split into four standalone runs. The stored integers suffice for the certificate comparisons.

| Part | Run | Recorded output |
|---|---|---|
|Minimum 128, two classifications and eight triple cases|[script](verify_base640.sh)|[output](base640_checks.txt)|
|Minimum 192|[script](verify_pencil640.sh)|[output](pencil640_checks.txt)|
|Remaining 15 cubic cases|[script](verify_high640.sh)|[output](high640_checks.txt)|
|Both radical cases|[script](verify_576quartic.sh)|[output](quartic576_checks.txt)|

These are computer-assisted mathematical arguments for independent review. The programs verify finite searches and inequalities. The reductions require mathematical review separately. The cumulative degree-eleven range uses the [corrected balanced 532 argument](cells532.md) and its [last comparison](cells532zero.md).
