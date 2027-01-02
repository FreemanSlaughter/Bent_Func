# Phase calculations at weight 656

We apply the [phase machinery at 640](high640.md) to the [five classes](class656hi.md) of weight 656 with minimum section at least 224. The labels b0, t0, t1, t2, t3 are those of the classification.

**Result.** The boundary class b0 is excluded. Hence at weight 656 the smallest hyperplane weight of T is 128, 192, or 224, and in the last case T is one of the four disjoint-triples words. For those four the same tests exclude all but 728 of the 1,554,296 phase records that pass the first spectral test. The remaining records are [listed](high656hi_survivors.txt). The [complete comparison](finish656.md) recovers all budget steps behind the listed endpoints and excludes every mask. Four of its budget steps in class t3, on the masks 36292490493952 and 36292624711680, rest on the period routine of the [checker at 640](check_high640.py), which formed integer sums where binary sums are needed. See the [erratum at 640](high640.md#erratum-january-2027). With binary sums the period test does not refute those four steps, and a replacement is being checked.

| Model | Cuts | Cover | After spectrum | After pairs | High caps | Direct | Certified | Rows | Left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|b0|36|1267969|1057728|6307|7|5756|6621|8|0|
|t0|91|78343|67843|152|16|455|31|11|16|
|t1|61|828773|684035|2397|60|6125|1044|18|6|
|t2|49|131109|109327|766|238|1982|219|41|564|
|t3|55|696851|693091|1662|108|3755|976|24|142|

The columns are explained below. Records are phase representatives and need not be inequivalent.

## Setup

Use the [degree-nine notation](phase576.md) and the setup of the [640 calculation](high640.md). With r=(−1)^q,

    B=(Y₀−2T)/4,   C=(Y₁−r)/4,   b=wt(B on T=0),   c=wt C,   e=3c+4z₁.

The basic defect is 7·656/16=287. By the [defect calculation](nine624e.md),

    d₀ even,    d₀≥288+3b/4,    144≤e≤S(1024+d₀/2)/32−128−4d₀.

Scan even d₀ from 288 through 1000. The checker verifies that the bound on e decreases and is below 144 at the end. For each d₀ it uses the largest b and the largest e. For 1024 magnitudes of 64 and an unused coordinate the phase is bent on the quotient. The [pair moment](typeii512.md) then gives 30b+9e≤5888, since 40·63 is deducted from 8408 for the basic term 287 in place of 224, as in the [statement for general weight](cubicfactor.md). Also e≤1920−4d₀ gives 3b+e≤768. In this case scan even b, which is legitimate because [b is even](phase576.md).

The [generator](gen656hi.cpp) is the 640 generator with the first test moved to d₀=288 and d₁=36. It uses linear parts of affine automorphisms found by the [Walsh search](boundary640.md) and checks that every generator used preserves the kernel of its projection. For the nine-bit cores the projection is chosen as at 640. For t3 it is the quotient by the ideal of x₁, y₁, u, whose span is invariant. The [cuts](cuts656hi.cpp) are the inactive eight-flats, from triples of core normals, as at 640.

## The comparisons taken from 640

All of the following are statements about one cut into eight parallel sections, or about one budget step. None depends on the weight of T.

* The [individual costs and zero charges](nine624e.md) give a floor for the inactive weight a on each cut at each cap on e. A step fails if a floor exceeds b, or if the floors sum to more than b times the largest point incidence.
* The [pair comparison](high640.md) gives a floor on e. Its helper is used unchanged.
* On cuts with all eight ranks six and e<768 use the [floors of the last 624 comparison](last624e.md) and their [two refinements](high640.md) by the projected derivative bound μ. Here μ is 64, 96, 112, or 128 according to the cubic top on the kernel of the slope, as proved there. The checker verifies for every slope that the fourth part vT₃ of the derivative is nonzero.
* If some cap on e is at least 768, the checker finds b<16 and e<804 at those steps, and a coupled cut with all ranks six. Then a=0, all eight C weights lie between 32 and 43, every section ignores its radical by [rigidity](last448.md), and C ignores the coupled direction, contrary to the nonzero derivative. This is the [first argument at 640](high640.md). The period argument used there for uncoupled records is not needed at 656. The column High caps counts these records.

The model-specific arguments of the 640 note and the [fibre count](fibres640.md) are not used.

## A coupled cut with vanishing inactive word

This test is new. Let a cut be coupled: some nonzero combination v of the coupling slopes is constant on its sections, with free direction h and projected derivative bound μ. Then h lies in every radical of the cut, and all ranks are at most six. Suppose a=0. Then K=0 and the fourth part of the C word on section i is Gᵢ=Γ(Pᵢ). Write dᵢ for its weight.

Let D be the set of sections whose C word depends on h. The derivative of C along h has weight at least μ on the ten-bit quotient. Each section is a union of pairs along h, so this weight is the sum of the derivative weights of the sections, and each is at most dᵢ. Hence D is nonempty and the dᵢ with i in D sum to at least μ.

* **Rank six.** Here dᵢ≥32 [as at 624](last624e.md), and dᵢ<44 forces invariance along the radical by [rigidity](last448.md) with a dummy bit. So dᵢ≥44 on D.
* **Rank four.** Here Gᵢ is the volume of the polar image, a nonzero product of four linear forms, and dᵢ≥16. A word of weight 16 is the indicator of a four-flat whose directions annihilate that image. They are the radical, so the word ignores h. By Kasami–Tokura the words of weight 24, 28, 30 have fourth parts x₁x₂(x₃x₄+x₅x₆), x₁x₂(x₃x₄+x₅x₆+x₇x₈), x₁(x₂x₃x₄+x₅x₆x₇), or x₁x₂x₃x₄+x₅x₆x₇x₈ up to linear equivalence. These need at least six coordinates and are not volumes. So dᵢ≥32 on D.
* **Rank at most two.** Here Gᵢ=0 and the word is cubic or lower. It is zero, or dᵢ≥32.

Consequently

    c ≥ min over nonempty D of  max(μ, Σ_D δᵢ) + Σ_(not D) ιᵢ,

with (ι,δ) equal to (32,44), (16,32), (0,32) for ranks six, four, and at most two. If the cap on e is below three times this minimum, then a≥16 on the cut. For instance with μ=128 seven ranks four and one rank six give the minimum 204, and the ranks 2,4,4,4,4,4,4,6 give 188.

In an exploratory run without this test one record of b0 remained, at the step b=80, e=528, where the linear program had value exactly 80. That run is not part of the verification.

## Multipliers

Let A be the incidence matrix of the inactive flats on the core of dimension d, and y the vector of floors at a budget step. The counts x of inactive B ones above the core points satisfy Ax≥y, 0≤x≤2^(11−d), and Σx≤b. A nonnegative integer row p with

    p·y − 2^(11−d) Σ max(0,(pA)ᵢ−100000) > 100000 b

contradicts this, by the [same proof as at 624](last624e.md). Unlike at 640 the rows are shared. The [file](high656hi.json) holds a short list of rows for each model, and a step is settled when some row of its model satisfies the inequality. For a run of steps with equal floor vectors only the largest b is tested. The column Direct counts steps failing the two incidence tests, Certified counts steps settled by a row, and Rows gives the number of rows, 102 in all. Every stored row is used.

## The remaining records

Each line of the [list](high656hi_survivors.txt) gives a model, the quadratic part g of the phase, and the budget steps b:e that are not settled. Bit i(i−1)/2+j of g is the coefficient of the product of coordinates i>j, with the core first, then the paired free bits, then the coupled ones. Each step shown is the one with largest b among steps with the same floors, with its caps on b and e.

For t0 the sixteen records have the single step 114:483, and for t1 the six records have the single step 96:532. For t2 the 1057 remaining steps have e between 480 and 603, and for t3 the 152 steps have e between 480 and 688. In exploratory runs the linear program had value 112 on the t0 steps and values from 92 to 96 on the t1 steps. The [complete comparison](finish656.md) excludes these steps.

## Controls

* The multiplier test is run on two small systems with known optimum. It certifies the value just below the optimum and refuses the optimum. It also refuses negative entries.
* The classification checks that every sign array is of signed integer type with entries ±1 before its Walsh transform, and that the five models are 0/1 arrays of signed type. This guards against unsigned wraparound.
* In checking mode the stored rows and the stored list are not regenerated. The run fails unless every stored row is used and the recomputed list equals the stored one. No optimization package is needed.
* The 728 remaining records show that the tests can fail.

## Verification

Run with NumPy 2, GNU C++17, and assertions enabled. The script compiles the helpers in a temporary directory, runs the [classification](check_class656hi.py), the [driver](check_high656hi.py), and then the [complete comparison](check_finish656.py). The [recorded output](656hi_checks.txt) is reproduced by

    bash verify_656hi.sh

The optional flag **--generate** recomputes the rows and the list with SciPy and verifies every inequality in integers before writing them.
