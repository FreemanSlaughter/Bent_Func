# Three or more period directions at weight 704

**Result.** All 79 [boundary](boundary704.md) and 16
[high](high704_models.txt) words of essential dimension at most eight
are excluded in degree nine. These 95 affine classes reduce to 26 cubic
parts. The comparison uses the even word only through its weight,
its hyperplane minimum and its periods.

## Two basic costs

Use the [defect notation](phase576.md). Write A for the shared cubic
part of T and the phase q, D for the even defect and e=3c+4z₁ for the
odd charge. With w=704 and m≥256 we have

    D even,    D ≥ 309+3b/4,    e ≥ 144.

All cubic parts here live on at most eight bits. Thus the phase Walsh
coefficients are multiples of 32. In the sign expansion a product of
four monomials could cover eleven coordinates only with at least three
triples, impossible on eight core bits. Products of three or fewer
monomials are also zero modulo 32 after summation. The [second-digit
bound](../spectral/cubic.md) gives p=0, 1024 or 2048 since the third
divided power vanishes. At p=0 we have e≤1920−4D. For p≥1024 use
e≤1664−7D/2, which implies D≤480 and hence the same bound. In particular

    e ≤ 680,     e+3b ≤ 684,     c+b ≤ 228.

Write Ψ(f) for the binary sum of products of unordered pairs of distinct
ANF monomials of f. By the [integer expansion](b21_672.md), B+Ψ(T) and
C+Ψ(q) have degree at most four and the same degree-four part. In
particular for any two independent period bits of T, their mixed
coefficient in B is quadratic or lower. If nonzero it forces **b≥48**.

Indeed, extend this coefficient to eleven bits, calling it J. A
minimum quadratic word has support a nine-flat. The other three
translates carry at least 384 ones of T in total since each two carry
at least 256. Thus at least 192 points in the support of J are inactive.
For a heavier word use wt J≥768 and wt(T+J)≥384 by
[Kasami–Tokura](cubicfactor.md), since A needs at least six variables.
This gives at least (768+384−704)/2 inactive ones of J. Divide by four
to count pairs of bits. Each inactive fibre of odd parity costs at
least one in b.

## Phase enumeration

The [checker](check_period704.py) verifies that the radical of the
third derivative is precisely the period space of T. Therefore any
linear transformation preserving A carries this space to itself. It
may change the lower terms of T without changing the hypotheses.

Use [cubic equivalence](boundary704.md) to group the models. On each
core the same search fixes a prefix of a basis and finds maps to
possible images of the next vector. All generators used are checked
by substitution. As in [phase576.md](phase576.md), split off k free
pairs and couple ℓ remaining free bits to independent core covectors,
discarding affine terms of q. The [generator](gen_t672.cpp) enumerates
coupling spaces modulo core symmetries and quadratic parts modulo
translations, shears and the stabilizer of the coupling space. With
CUBIC_ACTION the stabilizer acts affinely. The offset is the quadratic
part induced by substitution in the core cubic, evaluated on coordinate
pairs. Any subgroup suffices for coverage. There must be at least nine
used bits by Parseval, as in the earlier phase enumeration.

For each mask [period704.cpp](period704.cpp) computes the cap at D=310

    e ≤ S(1179)/32−128−1240,

where S sums the largest absolute Walsh coefficients. The cap decreases
with D by Parseval. For an upper bound on S(j) take the minimum of
jt+Σ(max(0,|W|−t)) at t=0,32,64. On every codimension-three core cut
where A restricts to zero, apply the [odd pair comparison](high640.md)
to the eight translates extended by all free coordinates. The fourth
parts are K+Γ(Pᵢ) for common K and the phase polars Pᵢ. This uses no
assumption on the values of T there. Also apply the [moment
floor](moment688.md). Write L for the maximum of the resulting lower
bounds on e. All records left have L>241 and use ten or eleven bits.

## An unused bit

If q ignores a period bit h, put U=ΔₕB and V=ΔₕC on the ten-bit
quotient. These are cubic or lower and U+V is quadratic or lower.
The [paired calculation](typeii512.md) gives

    5048−30b−9e ≥ c−wt V + wt(U on T=0) + 9 wt(1+U on T=1).

For clarity, this holds without assuming bentness of the quotient.
Set G=(9−rY₁)/4 with r the phase sign, and let Z sum G over h.
For the ten-bit Walsh matrix H and time restrictions u₀,v₀ of the
half sum and half difference of the signs on the dual h=0 slice,

    Z = 9/2−rHv₀/8,     ΣrHv₀=64(D+e/4+32).

Thus ΣZ²−ΣG²=17408−40D−9e−16 wt u₀ by Parseval and
ΣG²=4ΣZ−e. The left side is at least c−wt V by counting pairs
of odd entries. On the even side the sum over h of Y₀ divided by
four has squared norm 16 wt u₀. Its parity is T+U, and active pairs
with U=0 contribute nine except for losses at most eight per
exception counted by j. Substituting D=308+3b/4+j/2+z₀ gives the claim.

If V=0, a nonzero U costs b≥96 by the same quadratic comparison
as before, now dividing by two. If U=0 the last term costs 9·352.
Either contradicts L>241. Thus c≥wt V≥128. If b≥48 then b≤53,
c≤133 and the left side is at most 152. The cubic V must be a
minimum word. Hence T+U is nonzero since U has the cubic part of V
and A needs more than three variables. Its weight is at least 128
and at least 128−53 of those points are active, a contradiction.
Consequently **V≠0 and b<48**.

## A free pair or two coupled bits

If k>0 write q=yz+q₀. The checker verifies L>540 for every such
eleven-bit record, giving b<48. For the ten-bit records the preceding
argument already gives this. The yz coefficient of C is therefore
q₀ plus an affine word. It follows that

    c ≥ 256−max|W(q)|/4,

since the free pair doubles the quotient peak. This contradicts
the spectral cap on every such record.

In the remaining ten-bit records choose two free bits with independent
slopes λ,μ, in addition to h. The mixed B coefficients all vanish.
The mixed C coefficients involving h are affine and must vanish
since otherwise c≥256. The coefficient on the other two bits is
λμ plus an affine word. Unless c≥256 this is the indicator of a
single level of (λ,μ). These fibres already cost 128 in c. The h
derivative V on the eight other bits is a nonzero cubic or lower,
so at least 32 fibres have four ones instead of a baseline at most
two. Thus c≥192, contrary to the paired inequality.

## Three independent slopes

In each remaining record choose three free bits y with independent
slopes ν on eight bits x. The cubic coefficient in y is the same
affine word M(x) for B and C. Their quadratic coefficient vectors
H_B,H_C are quadratic or lower in x, and their sum is the three
pairwise products of slopes plus an affine vector. This follows by
expanding Ψ(q), as in [fibres640.md](fibres640.md).

Suppose M=0. Write r_B,r_C for the dimensions of the component spans.
They sum to at least three. For r_B positive, every nonzero combination
has at least 24 inactive core points by the quadratic comparison above,
now dividing by eight. Each fibre with any nonzero quadratic coefficient
costs at least two. Double counting over nonzero combinations gives
b≥48,72,84 at dimensions one, two, three. Similarly c≥128,192,224
at the three positive dimensions.

* If r_B=0, a component of H_C involving an extra linear variable is
  balanced and forces c≥256. Otherwise the union is a multiple of 32
  and at least 112, again forcing c≥256.
* For r_C≥2 and r_B≥1 the combined cost exceeds 228.
* For r_C=1 we need r_B≥2, hence L≤468. Choose a nonzero common
  radical direction h of the fibre polars of C. On the ten-bit
  quotient its derivative has fourth part v∧A for the corresponding
  slope v. The checker chooses slopes for which this is nonzero
  in every direction. Thus the derivative weighs at least 64. It
  is constant on each fibre, forcing at least 16 fibres to cost
  four instead of a baseline at most two. This gives c≥160, too much.
* For r_C=0 we need r_B=3, hence L≤432. On affine fibres the seven
  derivative weights on ten-bit quotients sum to at most 4c≤576.
  Each weighs at least 64, rising to 96 when A restricted to ker v
  is not a simple triple. Indeed a smaller positive quartic is a
  minimum word, so its fourth part is decomposable. The checker
  requires the seven lower bounds to sum to more than 576.

If M=1 then c≥256. Otherwise for nonconstant M let t count T ones
on its zero half in the eight core bits. We have 32≤t≤56. The odd
half costs at least 40+t in b and 128 in c. Thus L≤468 and c≤156.
On the even half H_C vanishes, since a nonzero component would cost
another 2·32. All three linear coefficients of C there vanish too,
since one nonzero coefficient of degree at most four costs 4·8.

Let α be the linear part of M. On ker α the three products νᵢ∧A
therefore vanish. If α involves any extra coordinate outside the
original cubic core, this would force the original A to be divisible
by all three slopes and have dimension three. For α outside the
slope span the three independent product polars of H_B on this half
force a union of at least 56 points by the same double count.
Consequently b≥40+t+2(56−t)≥96 and L≤396 in this case.

The checker tries three-dimensional subspaces of the available slopes
until all needed tests hold. It rules out each possible α by
substituting its pivot coordinate into A and testing divisibility
by the restricted slopes. A nonzero cubic is a simple triple exactly
when its linear factor space has dimension three.

## Reproduction

Run `bash verify_period704.sh` with NumPy 2 and GNU C++17. In the
[log](period704_checks.txt), each model ID is followed by the number
of cuts, masks generated, and counts after spectrum, first eight cuts,
moment comparison and all cuts. The last four columns count exclusions
by the paired cap alone, free pair, unused bit with two slopes and
three slopes. Of 176,858 masks, 1,874 reach these last comparisons.
