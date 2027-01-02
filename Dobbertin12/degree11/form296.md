# Sixty-one ten-bit quartics at weight 296

Let B have degree four and weight 296 on ten bits, with fourth part the divided square Γ(Q) of a nonsingular alternating form Q. There are **exactly sixty-one affine classes**, listed in [model296.hpp](model296.hpp) in the format of [the list at 292](form292.md). The enumeration and certification are those of form292.md with total 296. Only the light eight-flat needs a new argument.

## A light nonsingular eight-flat

Use the notation and the three facts of [form292.md](form292.md). We show that some nonsingular eight-flat has weight at most 62. Suppose not. Every such flat has weight at least 66 and every hyperplane has weight divisible by four between 132 and 164. By Fact 2 no hyperplane weighs 136, hence none weighs 160, and a hyperplane of weight 132 is constant along its vector. So F(a)=H(a)/8 takes the values 0, ±1, ±2, ±4 on nonzero a.

By Fact 3, ψ(a)=(H(a)+888)/8=F(a)+1 modulo two is a nonsingular quadratic form on ten bits. It has 496 or 528 zeros, one of them at a=0. So the number N₁ of nonzero a with F(a) odd is 495 or 527, and |F|=1 there. Let N₂ and N₄ count the magnitudes two and four. Parseval gives

    N₁+4N₂+16N₄ = 296·728/64 = 3367,    N₂+N₄ ≤ 1023−N₁.

Thus N₂+4N₄ is 718 or 710, while N₂+N₄ is at most 528 or 496. Hence N₄≥64 and some |F(a)|=4.

Fix such a. Its lighter hyperplane P has weight 132, and B is constant along vₐ on P. The eight-bit quotient g has weight 66 and degree at most four. For b orthogonal to a and outside {0,a},

    ĝ(b) = 2(F(b)+εF(a+b)),

which is two modulo four by evenness on seven-flats. So F(b)+εF(a+b) is odd, of magnitude 1, 3 or 5, and magnitude 5 needs the two magnitudes 4 and 1 with aligned signs. As 66·190 exceeds 255·36, some |ĝ(b)|=10. Choose b in its class with |F(b)|=4.

The lighter half R of P cut by b weighs 56. It lies in the lighter hyperplane of b. Otherwise the hyperplane through R other than P and the one cut by b would weigh 2·56. So B on R is constant along vₐ and v_b, and the six-bit quotient g₂ has weight 14 and degree at most four. Its nonconstant coefficients (ĝ(c)+ε′ĝ(c+b))/4 have magnitude at most five and are two modulo four, so all 63 have magnitude two. This contradicts 14·50=700. ∎

## Enumeration and certification

With total 296 the first three sections in nondecreasing weight order satisfy w₁≤62, w₁+3w₂≤296 and w₁+w₂+2w₃≤296. The three normal forms give the same 25051 light parameter sets and 16 full scans as at 292, since these do not depend on the total. The scans produce 575829 records including repetitions.

The [checker](check_form296.cpp) is [the program at 292](check_form292.cpp) compiled with total 296 and the new list. It asserts that the sixty-one values of Σ(D⁴+D³) are pairwise distinct, and matches every record to a representative by an affine isometry of the dual space verified on all 1024 signed values. By [signed inversion](form10.md) and [the recovery of Q](form276.md) this gives exactly sixty-one classes under arbitrary affine maps.

| Class | Σ(D⁴+D³) | Minimum D | Maximum D | Lightest eight-flat | Records |
|---:|---:|---:|---:|---:|---:|
|1|672264192|−100|84|46|2924|
|2|628125696|−92|68|46|9880|
|3|500527104|−84|68|46|5778|
|4|484847616|−76|68|46|16704|
|5|478064640|−76|68|46|8830|
|6|584454144|−84|60|46|1867|
|7|419598336|−76|60|46|9908|
|8|444542976|−76|68|46|23156|
|9|448155648|−76|60|46|15129|
|10|413356032|−76|52|46|26081|
|11|381898752|−76|60|46|25092|
|12|421072896|−68|68|46|9104|
|13|398266368|−68|60|46|7965|
|14|559091712|−100|60|46|2097|
|15|372609024|−76|52|46|23237|
|16|353882112|−68|52|46|45569|
|17|328765440|−68|44|46|5008|
|18|291016704|−60|44|46|6400|
|19|740315136|−84|76|46|2710|
|20|605614080|−76|92|46|2868|
|21|466735104|−76|76|46|15204|
|22|354865152|−68|76|46|9116|
|23|380841984|−76|68|46|8118|
|24|613773312|−84|84|46|5528|
|25|445771776|−68|84|46|13290|
|26|636923904|−76|92|46|11702|
|27|769314816|−84|92|46|6367|
|28|641249280|−76|100|46|7986|
|29|497553408|−84|76|46|5948|
|30|728838144|−76|108|46|2609|
|31|608735232|−76|92|46|4014|
|32|297799680|−60|68|46|10902|
|33|456830976|−76|52|46|10264|
|34|326258688|−68|68|46|19284|
|35|344838144|−68|68|46|6906|
|36|438325248|−76|52|46|9635|
|37|463638528|−76|52|46|3467|
|38|637022208|−76|92|46|7089|
|39|525324288|−68|92|46|2529|
|40|422252544|−68|44|46|1374|
|41|675704832|−76|100|46|34937|
|42|524881920|−68|92|46|6621|
|43|498143232|−84|76|46|3160|
|44|608759808|−76|84|46|12828|
|45|601288704|−84|84|46|3286|
|46|473370624|−68|76|46|4977|
|47|867815424|−84|100|46|4428|
|48|435621888|−68|44|46|2712|
|49|372903936|−68|60|46|6496|
|50|718393344|−68|100|46|4482|
|51|726921216|−76|100|46|18530|
|52|643411968|−76|92|46|5650|
|53|893030400|−76|108|46|2694|
|54|364204032|−68|76|46|16163|
|55|505417728|−68|92|46|10934|
|56|508047360|−76|84|46|5890|
|57|535695360|−84|76|46|1319|
|58|493154304|−68|84|46|4413|
|59|363712512|−76|68|46|1414|
|60|313479168|−68|68|46|7214|
|61|528003072|−68|92|46|6042|

The fifth column is the least weight of a nonsingular eight-flat, from the independent check.

## Verification

From the degree11 directory, with GNU C++17 and assertions enabled:

    g++ -O3 -march=native -std=c++17 check_form296.cpp -o /tmp/check_form296 && /tmp/check_form296
    python3 check_models292.py model296.hpp 296
    g++ -O3 -march=native -std=c++17 -DOMIT292=61 check_form296.cpp -o /tmp/control296 && /tmp/control296

The first command takes about one minute and 0.8 GB of memory. It also asserts that every listed class occurs among the records. The second takes about ten seconds and rebuilds the sixty-one words from the monomial lists, checking the weight, the fourth part, the invariants, the three facts, and a nonsingular eight-flat of weight at most 62. The third is a negative control. It leaves class 61 out of the list and must abort with an unknown invariant.

The list was produced by the same program compiled with -DDISCOVER, which reads no model file. Compiled with -DDISCOVER -DCOMPARE292 it searches without the list and then checks that each listed word is equivalent to exactly one class found. [The combined script](verify_fixedrad.sh) runs all of these, with [recorded output](fixedrad_checks.txt).

In the coset of least weight 46 there are 155874097 sections of weight at most 102. The program stores sections through weight 100 only. Heavier ones occur only as third sections beside two copies of the lightest word, and are visited by a second pass of the scan. The order of the search, and with it the record counts and the representatives found by discovery, depends on this choice. The classes do not.
