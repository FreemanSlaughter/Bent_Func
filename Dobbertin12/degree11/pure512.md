# Biased rank ten at 544, switched u=512 with a pure y cubic

Use the [switching notation and inequality](switch544.md). Assume v≠0 and u=512, so α is nonconstant. **For n=496 and 528, H has no pure cubic on y.** Here are the proof and [integer checker](check_pure512.py).

## A transform bound valid for every α

Write s=v·y and complete it to coordinates (s,b), with b of dimension five. Let m=L+β so M=s+m. Then

    Δ = Σ_x min(x²,(|x|−32)²)/16 ≥ 1536,

where x runs over the 1024 Walsh entries of U. The equality is Parseval. For each fixed y frequency, call the sixteen partial transforms over y alone tₑ. On each label U lives on s=m, Q=1+α. These sets have size 12,16 or 20, since the restriction of the nonsingular Q to either hyperplane has polar rank four. The sign exponent is A plus a quadratic or lower word there. The quadratic contribution to the parity of its weight on that set is zero by multiplying by the quadratic level indicator on b. In A, the level Q=0 consists of the origin alone, and the other seven points sum to zero and have Q=1. Thus

    tₑ ≡ 2(1+m(e)) mod 4.

Write t=2h and x=2H₁₆h, with H₁₆ the four-bit Walsh matrix. The entries x are constant modulo eight and divisible by four. More precisely x/4 modulo four has the form a+2P, with P quadratic and nonsingular. Indeed expand the Walsh signs as products of 1−2eᵢξᵢ. The constant term of H₁₆h is even. In H₁₆h/2 every linear coefficient is even since Σeᵢh vanishes modulo two. Every quadratic coefficient is twice an odd number because Σeᵢeⱼh modulo two is the complementary quadratic coefficient of L, equal to one. Higher terms vanish modulo four. The resulting four-bit quadratic polar has all off-diagonal entries one.

If a is even, at least six entries are 8 modulo 16, by the nonsingular quadratic weight formula. If a is odd, let ε be the signs ±1 congruent to x/4 modulo four. They are bent. The congruence x=4ε modulo 32 cannot hold everywhere, since inversion would give t=H₁₆ε/4 modulo two, odd everywhere. Hence at least one entry is at distance 12 from 32ℤ, the other fifteen at distance at least four. Either way the contribution to Δ is at least 24. Summing over the 64 frequencies proves the bound.

## The two possibilities for the cubic

Suppose H has a nonzero y cubic C. This is also the pure y cubic of D. As in the switching proof W≥40. Each label contributes at least 224 through dₑ or cₑ−jₑ, since cₑ is odd. The full budgets are 20352 and 25216.

**Case 1.** If C restricts nontrivially to ker v, then dₑ≥4 everywhere by the cubic minimum. Thus 192(40+64)+1536=21504 excludes n=496. For n=528 at least one section D on s=m has weight four, hence indicates an affine plane by the minimum-word theorem for Reed–Muller codes. Choose a reference plane indicator U₀ with that direction in b. Its cubic is the product of three independent forms. All weight-four sections are translates since this cubic determines their span of defining forms.

On s=m, D+U₀ has b polar mT plus an affine family in e, for a fixed polar T. Let S be the three-dimensional span of the pair products of the three defining forms, taking quadratic parts. A plane translate changes the polar by an element of S, and all eight changes occur. Any section with weight above four has weight at least eight. Indeed the difference from U₀ is quadratic or lower. For weight six this difference would have weight at most ten, hence eight by the quadratic weights in five variables. Its support would be a 3-flat meeting the reference plane in precisely three points, impossible. The weight is even by degree.

Modulo S, any nonzero component of the polar family occupies at least six labels, since m=L+β. This would add 6·4·192>25216−21504. Thus the family vanishes modulo S, forcing T in S as well. On either s level, D is a translate of U₀ plus an affine word. Above the base cost 21504 the allowance is **116 units of 32**.

**Case 2.** Otherwise the cubic is s times a nonzero b polar P. On s=m let the b polar of D be Tₑ=mP plus an affine family in e. At least six labels have Tₑ nonzero, with dₑ≥8. This gives

    192·40+1536+6·192·8+10·224=20672,

excluding n=496. For n=528, ten such labels would already require 192·40+1536+10·192·8+6·224=25920. Choose a scalar projection taking P to one. Its evaluation on Tₑ is a word λ=L plus an affine bit, necessarily of weight six. If any component modulo the span of P is nonzero, it is affine and its support adds at least four labels outside λ. This follows since an affine hyperplane meets the weight-six support in at most four points, by the quadratic weight formula. Hence Tₑ=λP. Rank four for P would require dₑ≥12 on six labels, costing at least 192·40+1536+6·192·12+10·224=25280. So P has rank two. Above the base cost 192(40+48)+1536=18432 the allowance is **212 units of 32**.

## Checking the residual costs

On R=0 and s=m write the restriction of F₀ as

    A + g(b) + aₑ(b),

where g is a common homogeneous quadratic and aₑ is affine on b. Indeed F₀=A+LQ+δ plus a quadratic, and here Q=α. The five slope bits of aₑ are linear functions of (1,e,m). Its constants sum to one modulo two, since δ is the sole fourth term after substituting s=m and Q=α. On R=0 and s=1+m, F₀ again has this form with the same g and possibly different affine terms.

For one label let k be the weight of the displayed restriction and i its overlap with D there. Let B be the weight of K on R=0,s=1+m. On R=M=0 we have K=F₀+D. Thus in units of 32 the section contributes

    6dₑ + 7k−6i + 7B.

For a family of flats let o be the largest overlap of the k points with any family member. Minimize the following lower bounds independently on each label, subject to the slope and constant conditions just given.

* In Case 1 use the eight parallel planes from U₀. After deducting the base dₑ=4 charge, take min(7k−6o,24+k). For B use the minimum weight of A+g plus any of the planes plus any affine word on the opposite section.
* In Case 2, for λ=0 take min(7k,96+k), since D on this section is zero or has weight at least 16. For λ=1 use the four weight-eight words with polar P. After deducting the base dₑ=8 charge, take min(7k−6o,48+k) since a larger weight is at least 16. In both cases bound B by the minimum weight of A+g+(1+λ)P plus an affine word on the opposite section, using any quadratic representative of P.

Here the opposite section always means Q=α, s=1+m, and 7B is added in all rows.

One may take α=e₁ since affine changes preserving the polar of L act transitively on nonconstant affine bits. The families of m and λ and the slope and constant tests are preserved. For m retain one representative under translations fixing α. In y the seven nonzero points of A have just one linear relation, their sum, and Q is one on these points and on their pair sums. Thus every permutation extends linearly and preserves Q. The possibilities for v up to this action are distinguished by meeting A in 6, 2 or 4 points, represented by the sum of the first one, two or three y coordinates respectively.

The checker tries all 155 plane directions or 155 rank-two polars, all 1024 choices of g and all allowed label patterns. For the surviving choices after local minimization it enumerates the slopes at a basis of six points (1,e,m), forces the slopes elsewhere, and tries constants subject to odd parity and the budget. The counts are before and after this last compatibility test.

| Case | v hits A | Minimum local total | Before | After |
|---|---:|---:|---:|---:|
| 1 | 6 | 60 | 220 | 0 |
| 1 | 2 | 60 | 220 | 0 |
| 1 | 4 | 96 | 48 | 0 |
| 2 | 6 | 188 | 330 | 0 |
| 2 | 2 | 188 | 330 | 0 |
| 2 | 4 | 208 | 100 | 0 |

This excludes the pure cubic. Run `python3 check_pure512.py` with NumPy 2 or later.
