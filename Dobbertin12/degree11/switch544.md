# A varying-radical exclusion at 544 for biased parity

Use the [only varying model](vary544.md) at w=544 with t=992 or 1056. Split x as in [the balanced calculation](bal544.md), writing e for four bits and y for six. In this note write δ=[e=1111]. Then

    B=A+LQ+δ,    J=B+zL,    A=[wt y=0,5 or 6],
    Q=⌈wt y/2⌉ mod 2,     L=[wt e=0,3 or 4].

Let q=T on the core, n=t/2 and M=Δ_z F=L+ℓ with ℓ affine. We treat ℓ=β(e)+v·y with v nonzero. Write R=q+M and u=wt R. **The possibility u=576 is excluded.** This result leaves u=448 and 512 for these slopes.

## Lifts and costs

As in [the switching argument](switch532.md), translate the X half in y and modulate both halves by a character to arrange R=Q+α(e), α affine. This is possible since the polar of Q is nonsingular and the change in M under translation is constant. For u=576 we have α=1. Put σ=(−1)^z, χ=(−1)^(α+ℓ), S=L−2δ over the integers, and set

    Z*=χ(2⌈wt y/2⌉−3−2σS),   V=(Z−Z*)/8,   H=V₀+V₁,
    D=(X₁−X₀−4M)/8,           K=F₀+M+D+LR.

Reduce quotient words modulo two. Indeed Z*≡Z modulo eight, with (−1)^q Z*=1 on J=0, by direct substitution. The integer lift of S has no cubic terms and has fourth coefficient −4. Also 2⌈wt y/2⌉ is wt y plus the parity bit. Thus coefficients of Z* in orders five and above vanish modulo sixteen, even after multiplying by χ. By the [Walsh divisibilities](linear11.md) V is quartic or lower, H cubic or lower. The lift of M is the XOR of L with an affine bit. In orders four and above its coefficients modulo four vanish except for the fourth coefficient 2 at δ. Therefore D=δ plus a cubic or lower word. The z difference of X+Z is

    4M+4χS+8(D+H) ≡ 4ℓ+8(δ+L+Lα+D+H) mod 16.

The left side has no terms in orders three and above modulo sixteen. Thus D+H+δ+Lα is quadratic or lower, and K=A+H plus a quadratic or lower word.

Use the [paired costs](switch532.md), now with wt M=512 and no exceptional position for Z*. Write W=wt(V on J=0), d=wt(D on M=0), c=wt(K on R=0), and I,j for the weights of D,DK on M=R=0. For p=(n+u−512)/2 let

    U=q(1−M)(−1)^F₀,    Δ=64p−4Σ(|hat U|−16)₊ ≥ 0.

The required inequality is

    224(c−j)+192d+32(I−j)+192W+Δ
       ≤ 152n+63232−112·544−16·512−96u.

At u=576 the right side is 14208 or 19072. Index section counts by e. Each cₑ is odd since the sixth coefficient of QKₑ is one. On L=0, Wₑ is at least the weight of Hₑ outside A. This is at least half the weight of Hₑ, since A+Hₑ has weight at least eight by the [six-bit Gram bound](r10pairs.md).

## Removing dependence on y

Suppose H has a pure cubic on y. Then W≥40. If the cubic restricts nontrivially to ker v, all sixteen dₑ are at least four by the five-bit cubic minimum, already impossible. Otherwise write s=v·y, with remaining coordinates b, and the cubic as s times a nonzero polar P on b. On M=0 substitute s=m(e)=L+β in D. Its b polar is mP plus an affine family in e, hence nonzero on at least six labels. On each such label dₑ≥8. Any label costs at least 224 from dₑ or cₑ−jₑ. The total is at least

    192·40+6·192·8+10·224=19136.

Hence H has no such cubic. On each label Kₑ is A plus a quadratic. The [integer enumeration](check_switch544.py) over all 32768 quadratic parts, using the 64 slopes and both constants on Q=1, gives cₑ≥3. For 112 quadratic parts the minimum is three, attained uniquely with every other choice costing at least nine. All other parts cost at least five.

The polar of D on M=0 is now affine in e. If it is nonzero somewhere, at least eight labels have dₑ≥8, costing at least 8·1536+8·672=17664 altogether. If the polar varies, H has a nonzero y polar on at least four labels outside L, since any nonconstant affine bit is one on at least four of those ten labels. This gives W≥4·(16−8)=32, impossible. A constant nonzero restricted polar would charge all sixteen labels. Hence each restricted Dₑ is affine. As a word of (e,b) the restriction has degree at most four by the substitution above. Thus d=0 or d≥32.

If d>0, its nonempty labels each weigh 16 or 32. Four such labels already cost at least 4·3072+12·672>19072. Two or fewer cost at least 192·32+14·672 in total with the other labels, and three cost at least 192·48+13·672. Hence W<24. A varying y polar of H would give W≥32, and a constant nonzero one W≥80. A nonzero affine section of H outside L would give W≥32−8=24. Thus H is affine in y on every label and vanishes off L. Every coefficient of its y slope is quadratic or lower in e, supported on L, so it is zero or L itself. This last fact follows by checking the 2048 four-bit quadratics including lower degrees.

## The zero restriction

If d=0 a nonzero y polar of H is again impossible. Indeed write D=(s+m)P(e,b) by the vanishing on M=0, with P quadratic or lower by taking the s difference. Its quadratic part can use only e. A pure b pair would create a forbidden mixed fourth term, and a mixed b slope would do the same because wedging a linear form in e with the nonsingular polar of L is injective. Write P₂ for this quadratic part. Its product with L has fourth coefficient one. Now H has at most a constant y polar by the identity for D+H. A nonzero polar costs 192·80+224·48>19072.

The slope of K+A in the s coordinate has quadratic part P₂, since α=1. It therefore differs from any constant on at least four labels. For a minimizing quadratic part of cost three we have c≥16·3+4·6=72. Otherwise c≥80. Accordingly W<24 again, so the y slope of H is supported on L. Its s coefficient must be zero or L. Neither has product with L of degree four. This contradicts the condition on P₂.

## The nonzero restriction

Here the b slope of D on M=0 has each coefficient affine in e plus a constant multiple of L, by the identity for D+H and the slope restriction on H. Any nonzero coefficient would occupy at least six labels. Thus d=32 on one whole label. The other fifteen labels cost at least 224·45, forcing n=528. They have a common quadratic part for K+A and at most two can differ from a minimum of three, since the allowance after 192·32 is 12928. As above each coefficient of the y slope of K+A is affine in e plus a multiple of L. Hence this slope agrees with the unique minimizing slope everywhere. A constant flip changes a minimum of three to 25 and is possible only on the exceptional label.

On the support of U we have F₀=K+D+L. Thus its sign comes from a single minimizing word and L, with at most one label flipped. Translation of e changes L in the sign only by an affine bit, preserving absolute transform sums. It can normalize m to L or its complement, with the choice forced by n. For each of the 112 words and 63 slopes v the checker evaluates Δ without a flip and for a flip on each level of L. Labels on one level give the same sum because the transform of each level indicator at nonzero frequencies has constant absolute value and the sign distribution after shifting a label is determined by inversion at that label. More explicitly, the signed sum of those fifteen signs depends only on L at that label. The minima are 7808, 7184 and 7152. Even the smallest gives

    192·32+224·45+7152=23376>19072.

This excludes the remaining possibility for u=576.
