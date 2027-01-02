# Fixed radical at weight 584

The [balanced fixed-radical argument](progress560.md) already rules out t=1024. Let t=992 or 1056 and let J be constant on the radical. With the [notation at 552](biased552.md), on ten core bits x and the radical bit z

    T=T(x),    J=B(x),    F=A(x)+zL(x),

where A+B is quadratic or lower, L is affine and n=wt T on the core is 496 or 528. Here wt B=292, so B is one of the [twenty-six core models](form292.md). **Both cases are impossible at w=584.** The argument is that of [weight 576](biased576.md). Every constant is recomputed for 584 and asserted by the [checker](check_biased584f.cpp).

After 112 per one of J and 256 at the zero of X the [channel allowance](aff528.md) is

    b(n)=136n+63488−112·584−256,    b(496)=65280,    b(528)=69632.

## Constant difference

**L=1.** Exactly one F value is one over each of the 1024−n inactive core points. The [constant-one proof](tenone.md) charges 112(w+1024−n)+256 and then 224 for each of at least 66 active parity ones. What remains of 136n+63488 is

    248n−66240−112·584 = −8640 at n=496,    −704 at n=528.

Both are negative, so L=1 is impossible. This is the first display of [genone.md](genone.md) at the present weight.

**L=0.** Put h=wt(A on T=0) and let W be the transform of T(−1)^A. Each entry of W is four modulo eight by the [uniform congruence](genzero.md). The [discrete estimate](tenzero.md) requires

    80n+224h+1024 ≤ 144n+224h−4 Σ (|W|−16)₊ ≤ b(n).

The outer inequality caps h at ⌊(65280−39680−1024)/224⌋=109 for n=496 and ⌊(69632−42240−1024)/224⌋=117 for n=528.

Work in the coordinates of the model. By the translation argument at 552 we may take T to be the model quadratic q or q+1, changing A by T times a linear word plus a quadratic or lower word. The first part vanishes on T=0 and shifts the frequencies of W. So it is enough to enumerate A=B+V over all quadratic or lower V with h within the cap. The checker does this by the [six plus four scan](aff528.md). For every such A it checks h≡2 modulo four, the congruence and Parseval for W, the left inequality, and that the middle expression exceeds b(n).

| Class | Corrections, n=496 | Least h | Least middle expression | Corrections, n=528 | Least h | Least middle expression |
|---:|---:|---:|---:|---:|---:|---:|
|1|6|102|74944|8|110|80128|
|2|6|106|75168|12|110|79392|
|3|4|102|74656|12|106|78576|
|4|0|—|—|2|114|79328|
|5|2|106|74832|2|114|79440|
|6|0|—|—|4|110|77376|
|7|0|—|—|0|—|—|
|8|6|106|76064|12|110|80800|
|9|0|—|—|8|110|79424|
|10|0|—|—|4|114|80592|
|11|0|—|—|12|102|78192|
|12|2|106|75200|8|102|78752|
|13|0|—|—|12|98|77248|
|14|2|106|74752|8|98|78720|
|15|0|—|—|12|106|79008|
|16|2|106|76144|10|98|77184|
|17|2|106|75248|10|102|78560|
|18|0|—|—|10|94|76192|
|19|0|—|—|12|102|79264|
|20|0|—|—|10|94|77904|
|21|0|—|—|10|94|77904|
|22|2|106|75888|8|98|78480|
|23|0|—|—|8|94|76736|
|24|2|102|75040|4|102|79536|
|25|0|—|—|6|114|79776|
|26|0|—|—|2|90|76752|

There are 36 corrections at n=496 and 206 at n=528. The least middle expressions are 74656 and 76192. Both exceed the allowance, so L=0 is impossible.

## Nonconstant difference

Put T′=T+L, n′=wt T′ and p=(n+n′−512)/2. Write X₁−X₀≡4L+8D and Z₁−Z₀≡8D′ modulo sixteen, with D,D′ cubic or lower and D+D′ quadratic or lower. Use the counts k,e,a,d,I,i and the even-channel term Δ≥0 of [552](biased552.md). The requirement is

    224(k+e)+192(a+d−i)+Δ ≤ R = b(n)−112(512+p−n)−80p.

| n | n′ | p | R |
|---:|---:|---:|---:|
|496|496|240|17408|
|496|528|256|14336|
|528|496|256|22272|
|528|528|272|19200|

Also k,e≥20 and k+e+I−2i≥66, by the [level and hyperplane estimates](aff528.md).

**d=0.** If d>0 and D′=0, then d≥128 and the price is at least 192·128+224·20=29056. If D′ is nonzero,

    2a = wt D′ + wt(B+D′) − 292 ≥ 128+232−292 = 68,

so a≥34. Then d≥96 costs at least 192(34+96)+224·20=29440. For d=64 the six-flat estimate at 552 gives 128·40+192·64+96(66−48)=19136, and adding 192·34 gives 25664. All three exceed the largest R.

**One ten-bit comparison.** Now h=k+e is the weight of K=A+L+D on T′=0, and A=K on L=0. The test is

    224h+192a+Δ ≤ R.

If D′ is nonzero, h≥66 forces a≤⌊(22272−224·66)/192⌋=39. Then wt(B+D′)=2a+292−wt D′≤78+292−128=242. By the [ten-bit gap](quartic10.md) this weight is 232, so B+D′ is the minimum model, and K differs from it by a quadratic or lower word. Use a≥34, an extra 6528. If D′=0, then a=0 and K differs from B by a quadratic or lower word.

Translate T′ to q or q+1 in the coordinates of the model as before. The limits on h are ⌊22272/224⌋=99 at n′=496 and ⌊19200/224⌋=85 at n′=528 for the twenty-six models. For the minimum model they are ⌊(22272−6528)/224⌋=70 and ⌊(19200−6528)/224⌋=56. The second is below 66 and leaves nothing.

For the twenty-six models the scan finds **no correction within the limit**. The table above shows this for the corrections through 109 and 117, and the scan covers them all. For the minimum model at n′=496 there are two corrections, both with h=66. For each L(x)=b·x+c with b nonzero and s=(−1)^c the checker forms

    p=(n′+sY(b))/2,    n=512−n′+2p,    Δ=64p−2 Σ_j (|W(j)+sW(j+b)|−32)₊,

where Y and W are the transforms of T′ and of T′(−1)^K. The price before Δ is positive when n=496. The other 2046 tests have n=528 and

    6528+224·66+Δ−22272 ≥ 5760 > 0.

Thus nonconstant L is impossible, and the fixed-radical cases at w=584 are excluded for t=992 and t=1056.

## A control

The same routine is run on the minimum model at w=464 and n=496 with L=0, where [the earlier proof](tenzero.md) found two records that this inequality does not exclude. It finds two corrections, both with middle expression 68544, below the allowance 78720 at that weight. The inequality is therefore able to fail.

## Verification

From the degree11 directory, with GNU C++17 and assertions enabled:

    g++ -O3 -march=native -std=c++17 check_biased584f.cpp -o /tmp/check_biased584f && /tmp/check_biased584f

This takes about five seconds beside check_aff528.cpp and model292.hpp. It asserts the two allowances, the four values of R, the three prices, the bounds 39 and 242, and every inequality above for every correction. [The combined script](verify_584f.sh) also runs the classification, with [recorded output](fixed584f_checks.txt).
