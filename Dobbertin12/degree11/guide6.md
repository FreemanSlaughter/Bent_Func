# Rank six in the twelve-variable problem

[Research summary](../RankSix.pdf) · [Earlier ranks](guide.md) · [Remaining possibilities](allranks.md) · [Finite checks](verify_six.sh) · [Saved output](six_checks.txt)

**Proposed theorem.** Let f be balanced on twelve bits, of degree eleven, with unnormalized Walsh peak at most 72. On the kernel of W/4 modulo two, let T be W/8 modulo two. The polar rank of T cannot be six. Together with the earlier exclusions this would require polar rank eight or ten.

This is a computer-assisted proof draft. The references below give the reductions and the arguments for the cases left by individual programs. The programs check only the finite comparisons. The proof still needs independent mathematical review.

## Setting and common estimates

Use the [normalization](linear11.md) and [Parseval inequality](allranks.md). There are 2048 points in the domain of T. At rank six the only possible weights are 896, 1024 and 1152. The [first argument for 896](radical6.md) and its [completion](finish6.md) are earlier work in this project. The rest of this guide covers the two larger weights.

Let X,Z be the even and odd halves of W/4 in the stated normalization. With r=(−1)^T, put F=(X−2T)/4 mod 2 and J=(Z−r)/4 mod 2. Use six paired coordinates x, with q=x₁x₂+x₃x₄+x₅x₆. The common degree-four part of F,J is

    C = x₁x₂x₃x₄ + x₁x₂x₅x₆ + x₃x₄x₅x₆.

Their sum has degree at most two. The shared cubic on the remaining five coordinates therefore makes sense. For any fixed values of those coordinates the quartic support has at least eight points, spans the six-space and has xor zero by [the Gram argument](radical6.md). Restriction to any five-flat retains a nonzero quartic, since the alternating form restricts to rank four.

Call T=1 active. Set j=wt(J)/32 and h=wt((1+T)F)/32. On active points let g=(−1)^F and P=(X−2g)/8 mod 2. Write ρ for the average of rZ. The following bound underlies both proofs.

    j + h + (Σ_active (324−X²))/3584 + (4/7)(8−2ρ)
       ≤ (4/7)(68 wt(T)/2048 + 7 − 1/8).

The right side is 327/14 at weight 1024 and 361/14 at weight 1152. The 1/8 retains the contribution from the origin. Use either 324−X²≥224P or 324−X²≥192P+4(18−gX). The latter permits a simultaneous common-frequency estimate. See [the index argument](index6.md) for both Parseval bounds and the case when J is independent of the internal bits. A nonzero polynomial of degree at most d on m bits has weight at least 2^(m−d). The quadratic weights follow from the Walsh formula for the polar rank. For the Reed–Muller weight gap used in the cubic arguments see Kasami and Tokura, “On the weight structure of Reed–Muller codes”, IEEE Transactions on Information Theory 16 (1970), 752–759.

## Weight 1024

Here T=q+z. Take the six x and the flip coordinate z as indices, leaving four internal coordinates w. Every nonzero alternating three-form on four bits is equivalent to one triple. Thus the following split is exhaustive.

| Common cubic on z,w | Analysis |
|---|---|
| Nonzero restriction to w | [Center the triple and compare projected labels](v.md) |
| Zero on w, with z times a rank-four form | [Two layers with rank-four difference](z4.md) |
| Zero on w, with z times a rank-two form | [Parallel images and triple bounds](z2.md) |
| Zero on all five bits | The matrix arguments below |

In the last row the internal polar matrices vary affinely with x alone, with the same linear part. Write d for the dimension of its image. At d=0 use [the index argument](index6.md) or [constant matrices](constant6.md). For d≥1 use [the variation argument](bal6vary.md) with the [common-factor](star6.md), [three-coordinate](triangle6.md) and [disjoint-pair](disjoint6.md) estimates. At d=1 the final pairs are treated in [the smaller pair proof](lowbal6.md), and at d=2 use [the common linear plane](star2bal.md).

## Weight 1152

Here T=q+x₁+x₂. Only x is used as index, giving 36 active and 28 inactive cells of 32 points. Choose a volume element on the five remaining coordinates. It identifies alternating three-forms with bivectors, whose ranks are 0, 2 or 4. This yields exactly the following three cases under change of basis.

1. **Zero cubic.** The same matrix dimension d is used. For d=0 apply [the index argument](index6.md) and [the constant case](ellconst6.md). For d=1 apply [the one-direction analysis](one1152.md) and [the last matrix pair](pair1152.md). For d=2 use [the plane analysis](plane1152.md) and [the common linear plane](star2ell.md). For all d≥3 use [the higher-dimensional argument](vary1152.md). Its parity and frequency estimates also apply to the other cases with the indicated changes in internal degree.
2. **A product z(w₁w₂+w₃w₄).** Use [the varying quotient maps](mixedfactor6.md) and [the constant and all-A cases](factor1152.md). Here the classes record the pair of matrix ranks on the two z layers.
3. **One triple.** Translate the three variables v to obtain δ(v)=[v=0]. With u the remaining two coordinates the polynomials are

       δ(v) + vᵀN(x)u + γ(x)u₁u₂ + L(x)·v + H(x)·u + B(x).

   The [normalization and zero maps](simple.md) and [other constant maps](fixed6.md) deal with constant (N,γ). For nonconstant maps use [the pure u coefficient](gamma6.md) if either γ is ever nonzero. Otherwise continue with the table below.

### The last mixed matrices

The two affine maps N are parallel in the six-space of 3 by 2 matrices. When both γ vanish, write 0,A,C for matrices of ranks 0,1,2. Here d is the dimension of the common direction. The [mixed comparison](mixed6.md) covers **all** pairs with C present or neither image containing zero. In the remaining cases one image is a linear space of rank at most one. Two independent rank-one matrices whose sum has rank one share a left or a right factor. A third matrix in the space must share that same factor, by testing its sums with the first two. When the other affine image also has rank at most one, its union with the direction is its linear span over the binary field. This proves the following coverage and excludes d>3.

| d | Remaining images, either order | Analysis |
|---|---|---|
| 1 | 0A and 0A | [Two aligned or opposite halves](line6.md) |
| 1 | 0A and AA | [Both choices of common factor](left6.md) |
| 2 | 0AAA and 0AAA | [Common left](left6.md) or [common right](rightboth6.md) |
| 2 | 0AAA and AAAA | [Common right, two parameters](right6.md) |
| 3 | Two images each with zero and seven A | [Common right, three parameters](right6.md) |

## Verification and scope

From the extracted project directory run `bash degree11/verify_six.sh` with Python 3.10 or newer and g++ supporting C++17. Leave assertions enabled. The [log](six_checks.txt) lists the 18 Python and six C++ runs. Some checks intentionally print surviving cases, which are then excluded in the linked arguments. For the earlier weights and ranks see the [full project instructions](../README.md). No search over all Boolean functions is claimed. The argument leaves the degree-nine and degree-ten questions and the six rank/weight choices in degree eleven.
