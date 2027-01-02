# Top-down rows in degree eleven: a cubic split at (5,0)

**Refereed: confirmed**, see the [review page](reviews.md#the-cubic-split-in-the-cell-50). Proved here: Lemmas A and B, and the bounds w≤896 (t=992) and w≤944 (t=1056) in the cell (5,0), with exact integer certificates. The section "Experiments" is scratch and proves nothing.

Notation is that of [r10pairs.md](r10pairs.md) and [r10lp.md](r10lp.md): t=wt T, w=wt J, T=q+ez, F=A+zM, J=B+zL, P is the common polar of M and L, Q is the polar of q, i=rank(P)/2, and j=rank(P+Q)/2. The local states and the labels q, f, g, m, u on the X side and the Z side are those of r10pairs.md. On the X side m=M, and on the Z side m=L.

## Results

1. **Lemma A (proved).** On each side the word ζ=f+u+qm has degree at most four and fourth part Γ(P+Q). In particular ζ is cubic or lower when j≤1.

2. **Lemma B (proved).** The word u_X+u_Z+ML is quadratic or lower. Consequently ζ_X+ζ_Z+(M+q)(L+q) is quadratic or lower. The proof below is for e=0 (t=992 and t=1056). A remark after it covers e=1 (t=1024), where the split gives nothing.

3. **The cell (5,0) (computer-verified, exact integer certificates).** In the cell (i,j)=(5,0) we have w≤896 at t=992 and w≤944 at t=1056. The published bounds in r10lp.md are 948 and 984. The column maxima over the live cells become 896, 800, and 944. The largest remaining entries at t=992 and t=1056 are still in the cell (5,0), followed by (4,1) with 872 and 912.

4. **M=q at t=992 (computer-verified).** In the cell (5,0) at t=992 every weight leaf with wt(q+M)≠0 is infeasible, with a Farkas certificate in top11.json using only the rows of r10lp.md. So M=q there. At t=1056 the leaves with wt(q+M)=1024 are infeasible and those with wt(q+M)=512 are bounded by 652.

No cell closes. The current table is in [top11_table.md](top11_table.md).

## Proof of Lemma A

By [allranks.md](allranks.md), f is a quartic or lower word with fourth part Γ(Q). By [r10pairs.md](r10pairs.md), u is a quartic or lower word with fourth part Γ(P) (section "A further quartic on each side"), and qm has fourth part QP with exterior multiplication. So ζ has degree at most four and fourth part Γ(Q)+Γ(P)+QP.

Over the binary field the divided square satisfies Γ(P+Q)=Γ(P)+Γ(Q)+PQ. Indeed, in coordinates the coefficient of Γ(R) on a four-set {a,b,c,d} is the sum, over the three splittings into two pairs, of r_ab·r_cd. Expanding (p+q)_ab·(p+q)_cd gives the two divided squares and the coefficient of PQ. Thus the fourth part of ζ is Γ(P+Q).

If j≤1 then P+Q has rank at most two. In suitable coordinates it is zero or x₁∧x₂, whose divided square vanishes. So ζ is cubic or lower.

## Proof of Lemma B

**Quarter functions.** Write frequencies as a=(a′,z) with a′ in F₂¹⁰. By the normalization of [linear11.md](linear11.md), C=X+Z is a signed character times half the Walsh transform of an eleven-variable Boolean function f₀. For a Boolean function on eleven bits, half the sum or difference of its Walsh values at (a′,0) and (a′,1) is the Walsh transform at a′ of its restriction to one of the two cosets of a hyperplane. Therefore C(a′,0)−C(a′,1) is a signed character on ten bits times the Walsh transform W_g of a ten-variable Boolean function g.

Expand (−1)^(a′·y) as the product of the factors 1−2a′ᵢyᵢ. Then

    W_g(a′) = Σ_I (−2)^|I| S_I a′^I,    S_I = Σ_{y⊇I} (−1)^g(y).

Each S_I is a sum of 2^(10−|I|) signs, so it is even when |I|≤9. Thus the multilinear coefficient on I is divisible by 2^(|I|+1) for |I|≤9. Multiplying by a signed character, which is ± the product of the factors 1−2λᵢa′ᵢ, preserves this property for |I|≤9, since a product of coefficients on I and J with I∪J=K has 2-adic order at least |I|+1+|J|≥|K|+1.

Modulo sixteen only the coefficients with |I|≤2 survive, with 4 dividing the linear and 8 dividing the quadratic coefficients. Write the linear coefficients as 4dᵢ. The second binary digit of a sum of k ones is k(k−1)/2 modulo two, so Σdᵢa′ᵢ modulo four equals ℓ+2π₁ with ℓ linear and π₁ quadratic. Hence

    C(a′,0) − C(a′,1) ≡ c + 4ℓ + 8π   (mod 16)

with c a constant, ℓ a linear word, and π a quadratic or lower word.

**Digits.** For e=0 the numerator x−y−4m of u is divisible by eight on both sides, and u is its quotient modulo two. So X₀−X₁≡4M+8u_X and Z₀−Z₁≡4L+8u_Z modulo sixteen. Since C=X+Z and 4M+4L=4(M+L)+8ML for bits M and L, where M+L is the binary sum,

    C(a′,0) − C(a′,1) ≡ 4(M+L) + 8(ML + u_X + u_Z)   (mod 16).

**Comparison.** Reducing modulo eight shows that c is divisible by four. Write c≡4γ₀+8γ₁ modulo sixteen with bits γ₀ and γ₁. Then c+4ℓ+8π≡4(γ₀+ℓ)+8(γ₀ℓ+γ₁+π) modulo sixteen, with binary sums inside the brackets. Reading the digit of weight eight gives ML+u_X+u_Z=γ₀ℓ+γ₁+π, which is quadratic or lower. (The digit of weight four gives the known affine relation M+L=γ₀+ℓ.)

**Conclusion.** By allranks.md, F+J is quadratic. Its restriction to z=0 is f_X+f_Z, which is therefore quadratic or lower. Now

    ζ_X + ζ_Z = (f_X + f_Z) + (u_X + u_Z + ML) + ML + qM + qL,

and ML+qM+qL=(M+q)(L+q)+q. This proves Lemma B for e=0.

**Remark (e=1).** For t=1024 the same argument works with the sum channel. On the X side u=(x+y−2+4m)/8 modulo two by r10pairs.md, so X₀+X₁≡2−4M+8u_X≡2+4M+8(M+u_X) modulo sixteen. On the Z side u=(x+y−4m)/8, so Z₀+Z₁≡4L+8u_Z. The quarter function C(a′,0)+C(a′,1) again has the form c+4ℓ+8π modulo sixteen, now with c≡2 modulo four. Comparing the digits of weight eight gives that ML+M+u_X+u_Z is quadratic or lower, and M is quadratic. The cubic split of the next section therefore also holds in the cell (5,0) at t=1024. It does not lower the bound there: in case I the program takes ζ_X=ζ_Z=0 and keeps 748.71, while case II gives 707.57.

## The cubic split at (5,0)

Let (i,j)=(5,0) and e=0. Then P=Q, so M+q and L+q are affine, and (M+q)(L+q) is quadratic or lower. By Lemma B the word ζ_X+ζ_Z is quadratic or lower, and by Lemma A both ζ_X and ζ_Z are cubic or lower. So exactly one of the following holds.

- **Case I.** Both ζ_X and ζ_Z are quadratic or lower. On each side and for ρ in {0, q, m, q+m}, the word ζ+ρ is quadratic or lower. By Dickson's classification (as in r10lp.md) its weight is one of the thirteen values 0, 256, 384, 448, 480, 496, 512, 528, 544, 576, 640, 768, and 1024.
- **Case II.** Neither ζ_X nor ζ_Z is quadratic or lower. For every quadratic or lower ρ, the word ζ+ρ is then a nonzero word of RM(3,10). Its weight is at least 2^(10−3)=128.

**The new rows.** In case II, for each side, each ρ in {0, q, m, q+m}, and each constant c, the number of positions of the side with ζ+ρ+c=1 is at least 128. This gives sixteen rows. In case I, for each of the eight words ζ+ρ, the weight lies in an interval [lo,hi] whose ends are Dickson weights. Both families are sums over positions of functions of the local state, so they are rows in the sense of r10pairs.md. They are valid for every function in the cell (5,0) at t=992 and t=1056, and only there.

**Certificates.** The file [top11.json](top11.json) has one list of leaves for each t. A weight leaf fixes some of the four quadratic weights wt M, wt(q+M), wt L, and wt(q+L) as in r10lp_check.py. It is either plain, with the rows of r10lp.md only, or split. A split leaf carries one leaf for case II and a tree for case I. A node of the tree splits one of the eight words at two consecutive Dickson weights a<b into the boxes [lo,a] and [b,hi]. So the leaves of a tree cover every assignment of Dickson weights. Each leaf has nonnegative integer multipliers and a scale. The verifier checks at every local state that the combination is at least the scale times the number of J ones, as in r10lp_check.py. The bound on w is the combined right side divided by the scale, rounded down to a multiple of four, which allranks.md justifies.

| t | leaves | largest leaf bound | bound on w | r10lp.md |
|---:|---:|---:|---:|---:|
| 992 | 19 | 898.57 | 896 | 948 |
| 1056 | 19 | 947.14 | 944 | 984 |

At both t the largest leaf is in case I, in the branch M=q, with ζ_X=q (so f_X=u_X) and wt ζ_Z=256. In case II the program gives 854.71 at t=992 and 888.71 at t=1056.

**Dependencies.** The certificates use a subset of the rows of r10lp.md, including weight floors. Some rows of r10lp.md rest on the simultaneous normal forms of (Q,P) cited there, but in the cell (5,0) we have P=Q, so that dependence is vacuous here. Lemma A uses the fourth part of f from allranks.md and that of u from r10pairs.md. Lemma B uses the character expansion of C from the normalization of linear11.md. A referee confirmed all results of this note, see the [review page](reviews.md).

## Experiments (scratch, no bounds)

All values below are floating-point optima of linear programs. They only show where the program does or does not move.

- **Joint signed correlations.** At each frequency exactly one of the two quarter transforms is ±1. Rows of the form ε₁ΣD_X^s+ε₂ΣD_Z^s≤1024, rows ΣD((−1)^q+ε(−1)^m)≤32768, and the rows |corr_q±corr_m|≤64(512+2^(9−j)) in the column i=5 leave every tested optimum unchanged. At t=992 these are (5,0) 950.71, (4,1) 875.96, (5,1) 830.82, and (5,2) 719.39. At t=1024 they are (5,1) 769.29, (5,2) 802.18, and (5,3) 758.04. At t=1056 they are (5,0) 984.71, (4,1) 914.82, (5,1) 872.54, and (5,2) 762.82.
- **Joint positions.** Pairing the X and Z states at each position (3681 joint states in the branch M=L=q of (5,0) at t=992), the cross Parseval identities ΣD_X^s D_Z^s=0, and 6144 floors for words in f_X, u_X, f_Z, u_Z, qM, qL, f_X+f_Z, and u_X+u_Z+ML leave 950.71 unchanged.
- **Branches.** At t=992 in the cell (5,0), only M=q survives on the X side. At t=1056 the branches with M≠q have optima 653.68 and 649.11.
- **The cells with j=1.** Lemma A makes ζ cubic in (4,1) and (5,1) as well. But there ζ_X+ζ_Z is quadratic only when M+L is constant, and the case with both sides not quadratic keeps the root optimum (875.96 and 914.82 for (4,1), 830.82 and 872.54 for (5,1)). The optimum takes f and u near their floors, so ζ is close to the quartic qm and every row ζ+ρ≥128 is slack.
- **Cross Dickson weights.** In the joint-position program for (4,1) at t=992 (14661 joint states), a best-first branching on the Dickson weights of the quadratic cross words f_X+f_Z, u_X+u_Z+ML, ζ_X+ζ_Z+(M+q)(L+q), each also plus q, and on wt(M+L) in {0,512,1024} kept 875.96 through 18 nodes. The coupling of the two sides at a position is free, so cross words rarely bind.
- **The sextic floor 66.** It is attained on the 528-point level of q (r10lp_sharp.py). On the 496-point level an information-set search found no word with sextic part Γ₃(Q) below weight 82. This is not a proof.

## Verification

Run `bash verify_top11.sh` from the degree11 directory (about 3 s on one core, 3.4 s in the recorded run). It runs

- `python3 check_top11_lemmas.py 2027 12`. This tests Lemmas A and B on twelve random normalized twelve-bit functions (five with e=0 and seven with e=1). Its negative controls check that the fourth part of f_X differs from Γ(P+Q), and that u_X+u_Z and ζ_X+ζ_Z without their correction terms are cubic. It needs NumPy.
- `python3 check_top11.py`. This verifies both certificate lists in exact integer arithmetic, the covering of all quadratic weights, and the tree splits. It then runs nine negative controls, each of which must be rejected: a tree with one child removed, a split that skips a Dickson weight, the rows rebuilt from f+u instead of f+u+qm, a case II leaf without its new rows, the case II floor 0 instead of 128, a claimed bound lowered by four, a weight leaf removed, the certificate applied to the cell (5,1), and a halved multiplier.

The transcript is [top11_checks.txt](top11_checks.txt). To regenerate the certificates run `python3 top11_gen.py` (2.7 s, needs highspy as r10lp_gen.py does).
