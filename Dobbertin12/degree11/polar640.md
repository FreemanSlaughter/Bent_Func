# The y polars at u=448 and wt M=640

In the [six-label model](six448.md) with n=528 and u=448, H and D must be affine in y on every label. We use the notation of that proof. In particular M=1+L, q=Q+M, K=F₀+M+D+LQ and D+H+δ is quadratic or lower. The pure cubic has been excluded. Let g be the common y polar of F₀+A+LQ. Denote by μ(g) the minimum on Q=0 for A plus a quadratic of polar g, allowing affine corrections. Recall the [six-bit minima](switch512.md). The value one occurs for zero and pol Q, with all nonoptimal corrections of cost at least 15. Value five has a unique optimum and next cost at least eleven. All other minima are at least seven.

In units of 32 put E=7(k+p)+6(d−i). We have

    E+6W+(Δ−1536)/32 ≤ 868,     Δ≥1536,     E+6 wt V ≤ 1480.

The odd test may be added independently to the first bound. Here k,i,d occur on the circuit L=1, p outside it, and the y polars of H,D are affine functions of e differing by a constant.

## Varying polars

Suppose both vary. If wt V≥192 then E≤328. Each nonzero D polar at a circuit label contributes at least 6·16+1. There are at least two such labels, and three are impossible with p≥10. Thus exactly two occur. The D polar is βP for an affine bit β, since an affine plane contains at most three circuit points. A rank of P above two would give d≥48, impossible. Outside the circuit β has six ones. The section polars in p are therefore g and g+P with multiplicities four and six. They cannot both have minimum one, so p≥26 and E≥192+7·26>328.

Thus V is an affine 7-flat by the minimum and gap. Since H is nonzero it too is a 7-flat, with z given by an affine bit on the flat for V. A nonzero y polar of H implies that the nonempty fibers are parallel four-flats, hence the support projects onto an affine hyperplane in e. Write the H polar as θP for a bit θ indicating this hyperplane. Here P has rank two. At least four outside labels are occupied, at cost at least 11 each in W since a four-flat meets A at most five times. If the D polar took no zero value then d≥96 and E+6W≥6·140+7·10+6>868. Thus it is βP where β equals θ or 1+θ.

Write x=2 or 4 for the number of circuit ones of β. For each occupied circuit label of H the W contribution is at least one. Indeed A+Q is nonaffine on every four-flat as checked in [the verifier](check_polar640.cpp). Thus W≥48 if θ has four circuit ones, and W≥68 if it has two. With μ=μ(g), ν=μ(g+P) we require

    6W + 96x + (56+x)μ + 7(8−x)ν ≤ 868.

This counts 6dₑ+kₑ on the x affected circuit labels and 7kₑ elsewhere, together with the p minima. At x=4 the smallest possible total is 872. At x=2 the possibilities are (μ,ν)=(1,5),(1,7),(5,1). Their minimum totals at W=48 are 748, 832 and 812 respectively.

On either affected label with a nonoptimal correction, the verifier gives

    6(dₑ−16)+7kₑ−6iₑ ≥ 45 if μ=1,   or ≥17 if μ=5.

It tries every direction and translate for a four-flat at weight 16. Above that the weight is at least 32, which suffices directly. At μ=5 we have g=P modulo pol Q. On an ordinary label a missed optimum costs at least 98 or 42 extra units respectively. Thus at most two of the six slopes differ from the preferred slope. Indeed in the first type even one ordinary and one affected miss would cost 142 extra, and in the second type one ordinary and both affected misses cost 66. Since the six slopes sum to zero, any discrepancy has a common value and occurs on two labels.

On the ten other labels test the signs of F₀ on Q=0. Up to a character, the exponent is A+g plus a slope varying by the first label bit and arbitrary label constants. Permuting the circuit allows this choice of bit. At μ=1 take g=0 and the slope change zero or a sum of one, two or three of the seven coordinate forms on (y,parity y), by permutation. At μ=5 the [triple description](switch512.md) allows g=y₁y₂ or (y₁+y₂)(y₁+y₃) up to affine terms and Q. Try every slope change. The checker tries all 32 systems of label signs modulo characters, using the [integer dual test](dswitch.md) with coefficient 36. The raw lower bounds R are 6500 for μ=5 and for μ=1 with no slope change, and 4600 for μ=1 in general. The odd penalty is at least R−32p since all mask values are at most one.

In the displayed budget replace 7(8−x)ν and the other p charges by their counterparts with coefficient six, then add R/32. Equivalently subtract the minimum p of 34, 46 or 26 from each of the above three totals before adding R/32. All exceed 868, using in the first type with a slope change the extra 88 from at least two misses. This rules out variation.

## Constant polars

A nonzero constant H polar gives wt V≥wt H≥256, impossible. Suppose the D polar is a nonzero constant P. It must have rank two since d≥144 at higher rank. The p minimum μ(g+P) must be one by 6·96+7·50>868, so g=P modulo pol Q and k≥30. Replace X by −X if needed to take g=P exactly. This adds q to F₀, M to D, and Q to K. The counts, absolute transforms used here and disjointness are preserved. We have W≤32.

The slope of K+A on the ten outside labels must vanish. Indeed two departures from its minimizing slope cost 196, exceeding the slack 868−576−70−30=192. If even one H section there is nonzero it costs at least 26 in W, precluding any departure. Otherwise the slope is affine on the ten labels, so cannot depart just once. A changed constant costs 7·34 units, also impossible. We have K=A on all ten labels. Since K+A+H is quadratic or lower, the slope of H there is affine, so vanishes by the same support bound. A constant-one H section costs 56. Finally the y slope of K+A is quadratic or lower in e, vanishes outside L and is thus a constant vector times L. Its constant term is cubic or lower in e and supported on the circuit. Any even sign pattern on the circuit is affine there. Consequently K=A+Lh with h affine.

### The six flat indicators

We claim d=96. The lower bound 6d+70+30≤868 gives d≤128. At d=128 equality requires k=30 and i=k. Then the F₀ slopes are constant by uniqueness, as are the D slopes on the circuit since K=A+Lh. A given slope for polar P either allows weights 16,48 or has weight 32 for both constants. Thus at d=128 there would be one D section of weight 48 and five of weight 16. Since the common slope determines a unique minimum flat, no nonempty common k support can lie both in the flat and in its complement. At d=112 a single section would have weight 32. The six slopes of D relative to a fixed quadratic sum to zero since they are affine on the circuit. The five minimum sections have slopes in the normal plane of P, forcing the last slope there too, impossible.

Write the six four-flat indicators as

    Dₑ=(a·y+r(e))(b·y+s(e))

for independent normals a,b and affine bits r,s. On the support of U the sign exponent is A+D up to an affine term since K=A+Lh. Adding constants to r,s changes D by an affine word. Thus for Δ only their linear parts matter. Permuting the circuit allows their values to be sorted modulo common translation. The verifier checks the resulting six count patterns for all 651 directions and gives Δ≥3584.

### Two simultaneous mask tests

The [last checker](check_constant640.cpp) takes one normal plane per orbit under permutations of the seven forms y₁,…,y₆,Σyᵢ. It verifies coverage of all 651 planes by the seven representatives. For each of the six count patterns above, restore arbitrary constants in r,s to calculate a lower bound t for 7k−6i. On Q=0 in each circuit label use F₀=A+D+h. For each common y slope of h minimize over the six label constants of even parity by taking the lighter choice on each label and paying the least change if necessary. Take the least t over these slopes and translations.

On the ten outside labels the odd sign of F₀, modulo a common character, has exponent

    A+(a·y)(b·y)+s(e)(a·y)+r(e)(b·y)+w(e).

Indeed the y slopes relative to A+LQ and the fixed product are affine on all labels, so their circuit values determine their extension. The sum of w over the ten labels has parity 1+Σ_{L=1}rs, since the constant part of F₀+A+LQ differs from δ by a quadratic and equals rs+h(e,0) on the circuit. This parity is unchanged by the translations of r,s. Take all label signs subject to this parity modulo affine signs. The latter preserve parity since each nonconstant affine bit has even weight outside the circuit.

The raw odd test with coefficient 36 gives a lower bound R before subtracting 32p=320. Thus

    32t+Δ+R ≤ 29312−192·96−224·10+320 = 8960.

Exactly eight comparisons pass this bound. For each, the checker supplies an integer mask of cap two, encoded by 360 digits in increasing label then y order on the odd test set Q=0,L=0. These feasible masks were found by a linear program and are verified directly by the [odd inequality](switch532.md), using coefficient 36−8A because K=A here. Each gives 1920 after the K adjustment. The required inequality 32t+Δ+1920≤8640 fails in all eight cases.

Compile check_polar640.cpp and check_constant640.cpp with optimization and GNU C++17 alongside channel532.hpp.
