# Two remaining triples for the affine radical

We treat offset zero, W of type 03, and the residual label triples (13,30,31) and (22,22,30). The [checker](check_line03tail.py) replays the [line test](detline1088.md) using its product tables. There are three detailed rows. Write P,R for the residual polars of the v,u labels and S for the residual polar of the mixed uv correction. The active size of the t=0 class is n₀. For each row the w label in F vanishes on both classes. The allowance 3264−f−j uses the old nonzero-frequency gain in f and leaves out any parity charges.

| n₀ | P,R,P+R | f | j | Allowance |
| ---: | --- | ---: | ---: | ---: |
| 64 | 13,30,31 | 949 | 2128 | 187 |
| 72 | 13,30,31 | 936 | 2128 | 200 |
| 72 | 22,22,30 | 936 | 2128 | 200 |

Whole-cell parity on active F vanishes. Otherwise it costs at least 6(24+28) for a varying residual affine target or at least 6·64 for a constant departure. The local mixed comparison on u,v forces H=S+P+R to have type 30 in every affordable assignment, so H=Q. Thus the paired transfer word E has fourth part C+PR, with C=Γ(Q). As in [the preceding argument](line03one.md), E costs twelve for each active one and fourteen for each inactive one.

## The triple 13,30,31

Here R=Q so the fourth part is Γ(P+Q) because P has rank two. The polar P+Q has rank six. Thus E has weight at least 16. This exceeds the first allowance at cost twelve per one.

For the second allowance, the v label on t=0 has weight 32, including 24 active ones. It is the indicator of a five-flat. If P involved the radical coordinate z, projection along z would map this flat bijectively to a hyperplane on the six core bits. T on t=0 ignores z and would restrict to rank four on that hyperplane, giving at most 20 active points. Thus P ignores z. At weight 16 the [seven-bit equality argument](line03one.md) makes E independent of z. Exactly eight ones are inactive since T on t=1 switches with z. This costs 208. Higher weights are at least 18 and likewise fail.

## The triple 22,22,30

In this case n₀=72, W=0, and the v,u residual polars P,R sum to Q. The surviving mixed assignment has S=0 for the uv correction. The baseline f=936 and j=2128 leave 200. The latter already includes 14·12 for the J paired discrepancy. A nonzero affine paired radical in J would cost 448 in place of 168, impossible. Thus J has two identical paired discrepancies. Denote this word by D, and write E for the [paired transfer word](detline1088.md) of F. It too is the same on both slices, since the w label is zero on paired F and the active parity vanishes. Both have fourth part

    G = C+PR = C+QP = Γ(P)+Γ(R).

Each weighs at least twelve by the product table.

On each paired slice of either F or J the three incident and diagonal edge words from the triangle argument have fourth parts Γ(P),Γ(R),G and sum to zero. Hence the sum of their weights is at least 8+8+12=28, with at most two ones per index. Outside the support of D or E, respectively, at least 14 minus its weight indices have a nonzero edge, if this number is positive. Each such index costs six per slice, above the charges for D or E. Indeed for a zero discrepancy on inactive indices the triangle is a triangle of zeros. For F on active E=0 an odd edge requires a parity error and we have charged no error there. Thus outside either support the additional cost is at least 12 max(0,14−weight).

If P involves z, the z component of G is zQℓ with ℓ nonzero. The kernel of multiplication by G on linear forms has dimension at most one, as in [the radical proof](linerad1088.md) and verified directly on all 40320 such forms by the checker. The support bound raises all three occurrences of the floor twelve for G to fourteen. Thus F pays at least 12·14+4 since E has two inactive ones by QG≠0. J pays at least 28 more than its baseline and at least twelve further units when wt D=14, by the improved edge sum of thirty. Any larger D weight alone suffices.

Otherwise both D and E are independent of z if they weigh less than sixteen. Indeed their z differences are quadratic or lower on six bits and any nonzero one costs sixteen. In that range the weights are multiples of four since each six-bit section has even weight. Thus J pays at least 24 above its baseline, whether D weighs twelve or more. At wt E≥16 this already suffices. At wt E=12 precisely six ones are active and six inactive since T is balanced on the paired class and switches under z translation. The combined extra charge is at least

    12·6 + 14·6 + 24 + 24 = 204 > 200.
