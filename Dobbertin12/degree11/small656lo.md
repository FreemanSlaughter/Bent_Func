# The three minimum-128 classes at 656

Let T be an eleven-bit cubic of weight 656 with a hyperplane section of weight 128. This is the smallest possible section weight in the [degree-nine reduction](progress640.md), where T is nonconstant on every affine hyperplane. **Exactly three affine classes occur, and each fails the phase conditions.** The argument follows the [weight-640 case](small640.md) with the constants recomputed for 656. No step beyond the phase cover, the defect budget, and the seven joint section comparisons is needed.

## Representatives

Use independent coordinates x=(x₁,x₂,x₃), a label u and seven further coordinates y.

| Class | T | Core bits | Nine-flat weight triples |
|:---|:---|---:|:---|
|S1|x₁x₂x₃+u(y₁y₂+y₃y₄+x₁y₅+x₂y₆+x₃y₇+1)|11|(128,256,272) seven times|
|S2|x₁x₂x₃+u(y₁y₂+y₃y₄+y₅y₆+x₁x₂+x₁x₃+x₂x₃+1)|10|(128,256,272) six times, (128,240,288) once|
|S3|x₁x₂x₃+u(y₁y₂+y₃y₄+y₅y₆+x₁y₇+x₂x₃+1)|11|(128,256,272) seven times|

The last column lists, for each of the seven zero nine-flats n·x=1+n·(1,1,1), u=0, the weights on its three other translates. They agree with the two triples allowed by the quadratic weight formula, derived in [the minimum-192 note](pencil656lo.md).

## Completeness

A section of weight 128 is a minimum word of the cubic Reed–Muller code on ten bits, so it is the indicator of an affine seven-flat. Let u=0 be this hyperplane and write the section as x₁x₂x₃. Then T+x₁x₂x₃ vanishes on u=0, so

    T=x₁x₂x₃+uG(x,y),    deg G≤2,

and F=x₁x₂x₃+G is the section u=1, of weight 528 and sign sum −32.

An affine map fixing u acts on the other ten coordinates w=(x,y) by w↦Mw+c+ut. On u=0 it is (M,c) and on u=1 it is (M,c+t). It preserves T on u=0 exactly when its x part is an affine bijection of the triple fixing the point (1,1,1). Since t is arbitrary, the map on u=1 can be any affine bijection of the form

    x↦A(x),    y↦Ny+Rx+d,                                        (1)

with A an arbitrary affine bijection of the triple. Thus F may be changed by every map (1).

Let 2t be the rank of the pure y quadratic part of G. Put it into t coordinate pairs. Shifting the paired coordinates by affine functions of x removes their couplings with x and their linear terms. Then

    G=Σ_{j≤t} y_{2j−1}y_{2j}+Σ_{i>2t} yᵢ sᵢ(x)+g(x),

with sᵢ affine and g quadratic or lower. Put h=x₁x₂x₃+g and V={x : sᵢ(x)=0 for all i>2t}. Summing over y gives

    −32=2^(7−t) Σ_{x∈V} (−1)^h(x).

So V is a nonempty affine subspace and the inner sum σ is −2^(t−2). Hence t≥2, and t≤3 by the number of y coordinates.

* **t=2.** Here σ=−1, so V is a single point and the three slopes have independent linear parts. A change of basis of y₅,y₆,y₇ and a translation of x in (1) give slopes x₁,x₂,x₃ and h(0)=1. The cubic term is unchanged up to lower terms, which we absorb into g. Now g(x)+g(0) is a quadratic vanishing at the origin, hence Σ xᵢaᵢ(x) with affine aᵢ, and it is absorbed by shifting y₄₊ᵢ by aᵢ. This is S1.
* **t=3 and s₇=0.** Then y₇ is absent and h has weight five on the triple. So h+1 is the indicator of three distinct points. Any three distinct points of the triple are affinely independent, so the maps A in (1) are transitive on such sets. Taking the three points of weight two gives S2.
* **t=3 and s₇ nonconstant.** Then V is a plane and h has weight three on it. Take s₇=x₁ by (1). The functions vanishing on V are the multiples of x₁. The multiples by affine functions are absorbed by shifting y₇, and the coefficient of x₁x₂x₃ is fixed. Thus F is determined by the restriction of h to V. The maps A fixing x₁ induce every affine bijection of V. They change x₁x₂x₃ by x₁ times an affine function, which is again absorbed. These bijections are transitive on the three-point subsets of V. Taking the zero of h at x₂=x₃=1 gives S3.

A constant slope s₇=1 would make V empty. This exhausts the cases.

The [checker](check_small656lo.py) verifies weight 656, the light section u=0, minimum hyperplane section 128, and maximum nonconstant Walsh magnitude 2·656−4·128=800 for each representative. Exactly one hyperplane has a section of weight 128 and exactly seven nine-flats carry zero. The absolute Walsh and autocorrelation histograms separate the three classes. As an independent test of the normal forms it draws random quadratic G, keeps the words of weight 656, and finds each of their invariants among these three. All three classes occur in the sample.

## The phase cover

Use B,C,b,c,j,z₀,z₁ and e=3c+4z₁ as in [the phase comparison](phase576.md). At weight 656 the [defect formulas](../spectral/cubic.md) read

    d₀=7·656/16+3b/4+j/2+z₀=287+3b/4+j/2+z₀ ≥ 288+3b/4,    d₁=e/4,
    144 ≤ e ≤ S(1024+d₀/2)/32−128−4d₀.

Here d₀ is even, z₀≥1 by balance, c≥48 by the [minimum exclusion](../spectral/minimum.md), and S sums the indicated number of largest absolute Walsh coefficients of the phase sign. The right side decreases with d₀ by Parseval, as at [576](phase576.md).

The odd phase q differs from T by a quadratic or lower word. Use core coordinates x₁,u,x₂,x₃,y₁,… from the low bit. The [generator](phase656lo_gen.cpp) is the [two-stage orbit enumeration](phase608.md) with two changes of input. The preliminary spectral test uses d₀=288 and d₁=36. The first projection is onto the products of two y coordinates. The driver supplies the derivative symmetries of the actual T, keeping those that preserve the span of the first four covectors, and the generator checks that every selected map preserves the kernel of the projection. For S2 the free coordinate is either absent from the quadratic part or coupled to a core covector. For S1 and S3 there is no free coordinate.

A translation of the odd half by s replaces the four phase polars on a cut by the same polars with labels shifted by s. The section comparison below is symmetric in the four C sections, so it does not depend on this choice.

## Seven cuts

For each nonzero mask n on x, fix n·x and u, numbering sections 0,1,2,3 with u the high bit and section 0 inactive. On each section T and q are quadratic or lower. If m is the weight of B on section 0, the [joint section comparison](phase576.md) bounds m below for every upper bound on e. It uses only the fourth parts K and K+Γ(Pᵢ) of the B section and the four C sections, so it applies verbatim. Each point of T=0 at u=0 lies on exactly four of the seven inactive sections. Hence the seven lower bounds are each at most b and their sum is at most 4b.

The driver scans even d₀ from 288 to 698, with b≤4(d₀−288)/3 and the spectral bound for e, checking monotonicity and failure by the endpoint.

| Class | Cover | Generator | Defect | Seven cuts | Least excess |
|:---|---:|---:|---:|---:|---:|
|S1|297056|293358|293358|0|80|
|S2|5004|4582|4582|0|24|
|S3|13255|12913|12913|0|79|

The columns count records in the cover, records passing the preliminary test, records with a nonempty budget, and records passing the seven cuts. The last column is the least value, over all records and all budget rows, of the required lower bound for b minus the allowed upper bound. It is positive, so **no phase survives**.

## Controls

* With the weight-640 inputs and constants the same generator and cost pipeline reproduce all thirteen recorded rows of [the weight-640 table](small640.md), on four to eleven core bits, including their 527 surviving records. So the comparison can be passed.
* For each class the checker draws 400 random quadratic differences on all eleven bits, computes the spectrum and the seven lists of section half-ranks directly from restrictions of the phase, and confirms that these invariants occur in the cover. The half-rank lists are taken up to the sixteen label shifts described above and up to the order of the cuts. An earlier version of this test without the label shifts failed, as it should.

## Reproduction

Run with GNU C++17, Python 3.10 or later, NumPy 2 and assertions enabled, in the degree11 folder.

    mkdir -p /tmp/small656lo
    g++ -O3 -march=native -std=c++17 phase656lo_gen.cpp -o /tmp/small656lo/gen
    g++ -O3 -march=native -std=c++17 -shared -fPIC phase576bounds.cpp -o /tmp/small656lo/lib.so
    python3 check_small656lo.py /tmp/small656lo/gen /tmp/small656lo/lib.so /tmp/small656lo

The run takes about three minutes. The [verification script](verify_656lo.sh) runs this together with the [minimum-192 checks](medium656lo.md), and its output is [recorded](656lo_checks.txt).
