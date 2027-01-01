# Twenty-six ten-bit quartics at weight 292

Let B have degree four and weight 292 on ten bits, with fourth part the divided square Γ(Q) of a nonsingular alternating form Q. There are **exactly twenty-six affine classes**. In [the representative list](model292.hpp) the quadratic q is the sum of the five adjacent pairs, and the quartic is the sum of all products of two whole pairs plus the indicated monomials of degree at most three. Each mask selects the variables of one monomial starting with bit zero, and −1 terminates each list.

The proof follows [the classification at 288](form288.md). Two points are new. The light eight-flat needs a different argument because the hyperplane transform is no longer divisible by eight. The eight-bit enumeration of [quartic8.md](quartic8.md) has a gap, which is recorded and repaired below.

## Three general facts

These hold at every weight w. For a covector a write vₐ for the vector with a(x)=Q(vₐ,x), and ⟨a,b⟩=Q(vₐ,v_b). Call an eight-flat nonsingular if Q is nonsingular on its direction space. Let H(a)=Σₓ B(x)(−1)^(a·x).

**Fact 1.** For independent a,b each flat {a=α, b=β} has weight two modulo four if ⟨a,b⟩=1 and zero modulo four if ⟨a,b⟩=0. Every affine hyperplane is a union of two parallel nonsingular eight-flats. Its weight is divisible by four.

*Proof.* If ⟨a,b⟩=1 the flat is nonsingular and the restriction has fourth part the divided square of the restricted form, as in [the four-section reduction](quartic10.md). Its weight is two modulo four by [the eight-bit count](quartic8.md). If ⟨a,b⟩=0 take a symplectic basis with vₐ=e₁ and v_b=e₃, so a=x₂ and b=x₄. With pᵢ the five pair products, the restriction of Γ(Q) has fourth part p₃p₄+p₃p₅+p₄p₅, which involves only six of the eight free coordinates. In the integer lift modulo four only pairs of complementary quartic monomials contribute to the sum of values, and there are none. For the hyperplane {a=j} choose b with ⟨a,b⟩=1 and split by b. ∎

**Fact 2.** Fix a≠0 and a hyperplane P={a=j}. It is invariant under x↦x+vₐ. Let m be the number of pairs {x,x+vₐ} in P with exactly one point in B. Then

    m ∈ {0,64,96,112,120,128,136,144,160,192,256},

and over the 256 splittings of P into two nonsingular eight-flats the mean square of the difference of the two weights is m.

*Proof.* In a symplectic basis with vₐ=e₁ we have a=x₂ and the derivative of Γ(Q) in direction e₁ is x₂(p₂+…+p₅). The remaining part of B is cubic or lower. So on P, where x₂ is constant, the derivative u(x)=B(x)+B(x+vₐ) has degree at most two. It is invariant under vₐ, hence a word of degree at most two on the eight-bit quotient of P, and m is its weight. The listed values are the weights of eight-bit words of degree at most two.

The splittings of P are given by the covectors b with b(vₐ)=1, and b, b+a give the same splitting. Put δ(b)=Σ_{x in P} B(x)(−1)^(b·x). The word G(x)=B(x)−B(x+vₐ) on P, extended by zero, takes the values ±1 at 2m points and has transform δ(b)(1−(−1)^(b(vₐ))). Parseval gives 4Σδ(b)²=1024·2m over the 512 covectors with b(vₐ)=1. ∎

**Fact 3.** Put ψ(0)=0 and ψ(a)=(H(a)+3w)/8 modulo two for a≠0. Then ψ is a quadratic form on the covectors with polar ⟨a,b⟩.

*Proof.* By Fact 1 the hyperplane {a=0} has weight (w+H(a))/2 divisible by four, so the quotient is integral. The flat {a=0,b=0} has weight (w+H(a)+H(b)+H(a+b))/4, which is 2⟨a,b⟩ modulo four for independent a,b. Substituting H=8ψ−3w modulo sixteen gives ψ(a)+ψ(b)+ψ(a+b)=⟨a,b⟩, using that w is divisible by four. ∎

Fact 3 is not used at 292. The [independent check](check_models292.py) confirms all three facts on the representatives.

## A light nonsingular eight-flat

We show that some nonsingular eight-flat has weight at most 62. Suppose not. By Fact 1 every such flat has weight at least 66 and every hyperplane has weight divisible by four between 132 and 160.

*No hyperplane has weight 136 or 156.* A hyperplane of weight 136 splits only as 66+70. Every splitting then has squared difference 16, so m=16 in Fact 2, which is not an admissible value. The complement of a hyperplane of weight 156 has weight 136.

*A hyperplane of weight 132 is constant along its vector.* Every splitting is 66+66, so m=0.

Hence h(a)=H(a)/4 is odd with |h(a)| in {1,3,7} for a≠0. Parseval gives

    Σ_{a≠0} h(a)² = 292·732/16 = 13359 > 9·1023,

so some |h(a)|=7. Fix such a. Its lighter hyperplane P={a=j} has weight 132 and B is constant along vₐ there. The quotient g is an eight-bit word of weight 66 and degree at most four. For b orthogonal to a and outside {0,a}, its transform is

    ĝ(b) = ½ Σ_{x in P} B(x)(−1)^(b·x) = h(b)+εh(a+b),     ε=(−1)^j.

This is two modulo four, since g has even weight on every seven-flat by degree. From the values of h, the magnitude |ĝ(b)| is 2, 6, 10 or 14. Magnitude 14 needs |h(b)|=|h(a+b)|=7 and magnitude 10 needs the two magnitudes 7 and 3. As 66·190=12540 exceeds 255·36, some |ĝ(b)|≥10. Replace b by a+b if necessary so that |h(b)|=7.

The two halves of P cut by b weigh 66±ĝ(b). Let R=P∩{b=i} be the lighter one, of weight 66−|ĝ(b)|. The hyperplane {b=i} is the lighter hyperplane of b. Otherwise it weighs 160, the flat {a=1−j, b=1−i} weighs 132−(66+|ĝ(b)|), and the hyperplane {a+b=j+i} weighs 2(66−|ĝ(b)|)<132. So B on R is constant along vₐ and along v_b. Both vectors lie in the direction of R since ⟨a,b⟩=0, and they are independent. The six-bit quotient g₂ of R has weight (66−|ĝ(b)|)/4 and degree at most four.

If |ĝ(b)|=14 this weight is 13. A six-bit word of degree at most four has even weight. Hence no coefficient of g has magnitude 14.

If |ĝ(b)|=10 the weight is 14. For c orthogonal to a and b and outside their span, the coefficients are

    ĝ₂(c) = (ĝ(c)+ε′ĝ(c+b))/4,     ε′=(−1)^i,

of magnitude at most (10+10)/4. They are two modulo four by evenness on five-flats. So all 63 have magnitude two. This contradicts Σ_{c≠0} ĝ₂(c)² = 14·50 = 700. ∎

## A third eight-bit normal form

[The eight-bit reduction](quartic8.md) fixes a direction b, writes the word modulo quadratic terms as C₃(y)+ab q₃(y)+bA(y)+aB′(y)+D′(y), and bounds the weight of the derivative in b by 128−64/2^i−64/2^k, where i,k are the half-ranks of A and A+q₃. It then states: "Since i+k≥3, unless some direction has unordered half-ranks (0,3) or (1,2), the sum is at least 255·96 > 2·62·194."

**This step is wrong.** The pair (1,3) occurs and gives only 128−32−8=88. Since 255·88=22440 is below 2·58·198=22968, the two normal forms A=0 and A=y₀y₁ used there do not cover a word of weight 58 or 62 all of whose directions have half-ranks (1,3) or a pair with bound at least 96. Weights through 54 are covered, because 2·54·202=21816<22440. Every program sharing check_quartic8.cpp inherits the gap, including the classifications at 260 through 288.

The repair adds the missing form. Let A have half-rank one, with polar x∧y for covectors x,y. The polar of A+q₃ has a kernel exactly when ⟨x,y⟩=1, so the pair (1,3) means that x,y span an isotropic plane. The symplectic group is transitive on these, so A=y₀y₂ in suitable paired coordinates. [The section routine](sections292.cpp) runs the three forms A=0, y₀y₁, y₀y₂. It asserts over all 32768 polars that every other pair of half-ranks has bound at least 96, and that 255·96 exceeds 2·62·194. For the third form the group reducing D′ is generated by the transvections y↦y+⟨y,v⟩v with y₀(v)=y₂(v)=0, the exchange of the first two pairs, the shear y₀↦y₀+y₂, y₃↦y₃+y₁, and further products of transvections. Each generator is tested to be an affine bijection fixing q₃ exactly and fixing the polar of A. A smaller group would only lengthen the list. This gives 468 representatives of D′ and 3614 candidate parameter sets after the derivative test.

Of these, 3160 contain a word of weight at most 62. **Each is carried into one of the sixteen scanned parameter sets of the first normal form by an affine isometry of the eight-bit form**, using the certified matching of [the section cache](form280.md). The checker asserts that all sixteen scans start in the first normal form and none in the third. For the lightest word of every one of the 25051 light parameter sets it also recomputes the truth table from the monomials and checks the weight and all 256 signed transform values directly.

Consequently every eight-bit coset C₄+D+RM(2,8) containing a word of weight at most 62 is equivalent, under an affine map preserving the form, to one enumerated before. The table of [quartic8.md](quartic8.md) and the ten-bit classifications from [quartic10.md](quartic10.md) through [form288.md](form288.md) are statements invariant under such maps, so they stand. With total 288 in place of 292 the new checker reproduces the sixteen classes of form288.md with the same record counts and the same representatives.

## Enumeration

Use the [four-section enumeration](quartic10.md), the [section cache](form280.md) and the [reduction by transvections fixing the first section](form288.md), with total 292 and the three normal forms. Within one scan let l be the smallest weight. The first three sections in nondecreasing weight order satisfy w₁≤62, w₁+3w₂≤292 and w₁+w₂+2w₃≤292, so they lie in the list of sections through (292−2l)/2. The polar of the fourth section is forced and all 512 affine options are tested.

The three forms give 12535, 11584 and 3614 candidates. Of these 11971, 9920 and 3160 contain a section of weight at most 62. The 25051 light sets are covered by 16 full scans, which produce 181051 records including repetitions.

## Certification

For each record the [checker](check_form292.cpp) forms the signed transform D of [form10.md](form10.md) in the standard paired coordinates and evaluates Σ(D⁴+D³). The twenty-six representatives have pairwise distinct values, asserted at startup. As [the fourth part determines Q](form276.md), the representatives are inequivalent under arbitrary affine maps. Every record has one of the twenty-six values. The program then finds an affine isometry of the dual space carrying the reference frame of that representative to the record, and verifies all 1024 signed values and the pairing matrix of the ten difference vectors. By [signed inversion](form10.md) the record is affinely equivalent to the representative. An unknown value or a failed match aborts.

| Class | Σ(D⁴+D³) | Minimum D | Maximum D | Lightest eight-flat | Records |
|---:|---:|---:|---:|---:|---:|
|1|644530176|−88|72|46|3958|
|2|610566144|−80|72|46|9893|
|3|547700736|−88|64|46|9946|
|4|397787136|−72|56|46|18315|
|5|391200768|−80|56|46|5900|
|6|432390144|−72|72|46|9282|
|7|360333312|−72|56|46|26416|
|8|598474752|−80|72|46|6280|
|9|386285568|−72|72|46|10669|
|10|313393152|−64|56|46|5636|
|11|511721472|−72|88|46|7013|
|12|608993280|−80|88|46|13261|
|13|551239680|−72|96|46|9004|
|14|685080576|−80|96|46|3886|
|15|470777856|−72|80|46|8045|
|16|492552192|−80|96|46|2909|
|17|586924032|−80|88|46|4567|
|18|819068928|−72|104|46|3731|
|19|495747072|−72|88|46|5600|
|20|543080448|−72|104|46|1116|
|21|929169408|−72|104|46|2029|
|22|643842048|−80|96|46|5069|
|23|711376896|−72|104|46|5520|
|24|623788032|−88|88|46|1871|
|25|361021440|−64|56|46|939|
|26|768000000|−64|112|54|196|

The fifth column is the least weight of a nonsingular eight-flat, from the independent check. Record counts depend on choices in the cache.

## Verification

From the degree11 directory, with GNU C++17 and assertions enabled:

    g++ -O3 -march=native -std=c++17 check_form292.cpp -o /tmp/check_form292 && /tmp/check_form292
    python3 check_models292.py
    g++ -O3 -march=native -std=c++17 -DOMIT292=26 check_form292.cpp -o /tmp/control292 && /tmp/control292

The first command takes about 25 seconds and prints the counts above. The second takes about five seconds. It rebuilds the twenty-six words from the monomial lists with NumPy and checks the weight, the degree and fourth part, the invariants, the three facts, and a nonsingular eight-flat of weight at most 62. The third is a negative control. It leaves class 26, the rarest, out of the list and must abort with the unknown invariant 768000000. The list itself was produced by the same program compiled with -DDISCOVER, which reads no model file. [The combined script](verify_584f.sh) runs all of these, with [recorded output](fixed584f_checks.txt).

Reproducing the run checks the finite enumeration. It does not check the reductions above, which are the proof.
