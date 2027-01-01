# No e variables in the even correction when H vanishes

Work at [weight 548](model548.md), with biased t, u=384 and M independent of the four remaining coordinates y. Use e on six bits. With the last four original coordinates y plus parity(e) times the all-ones vector, put

    L=[wt e in {0,1,4,5}],  S=[wt e in {0,5,6}],
    Q=[wt y in {0,3,4}],   A=[y=0],    B=A+LQ+S,   J=B+zL.

Here Q has weight six. Normalize by the [translation argument](label544.md) to M=L+b, q=Q+M, where b=0,1 corresponds to n=496,528 respectively. This uses that M differs from L by an affine bit of e, and that q+M is independent of e by its bias. With χ=(−1)^b, σ=(−1)^z, dᵧ=3−2⌈wt y/2⌉ and R=L−2S+4[e=111111] over the integers write

    Z*=χ(dᵧ−2σR),   V=(Z−Z*)/8,     H=V₀+V₁,
    D=(X₁−X₀−4M)/8,  K=F₀+M+D+LQ,   P=K+A.

Quotients are reduced modulo two. We prove **if H=0 then P depends only on y**. The resulting P has degree at most two. This leaves the H≠0 cases and the remaining low-dimensional sign problem separate.

## Costs

The six coefficients of dᵧ and eight of 2R have normalized magnitude one half, all others vanish. The congruence Z*≡Z modulo eight follows from the weights of e and y, and Z*=(−1)^q whenever J=0 except at e=111111,y=0,z=1. Since M=L+b, the difference along z of X+Z is congruent modulo sixteen to

    4M+4χR+8(D+H) ≡ 4b+8(L+S+D+H).

Thus D+H+S is quadratic or lower, by the [integer divisibility](linear11.md). Also F₀=B+T for a quadratic or lower word T on the core, so P+H is quadratic or lower.

Let k be the weight of F₀ on M=Q=0. Let dⱼ be the weight of D on M=0,Q=j, pⱼ the weight of P on M=j,Q=0, and i the overlap of F₀ and D on M=Q=0. On Q=0, A=0. There F₀+D=P on M=0 and K=P on M=1. Thus p₀=k+d₀−2i. By the [paired comparison](switch532.md) we require

    E=7(k+p₁)+6(d₀+d₁−i)=4k+3d₀+6d₁+3p₀+7p₁,
    32 E + Δ ≤ 32·(1044 or 1132),     Δ=64 wt U−4Σ (|hat U|−16)₊,
    U=(1−M)Q(−1)^F₀.

The allowance includes 192 for the single possible exceptional position of Z*. The [six-label transform estimate](labels_next.md) gives Δ≥1536. Indeed Q=1 gives six y points forming an affine circuit and the partial transforms in e are from the same magnitude list {2,6,10,14,18,22,26,34}, verified in the [checker](check_label384.py). Thus E≤996 or 1084 respectively.

## Nonzero e polar

Assume H=0. For a homogeneous e quadratic g, write μ(g) for the minimum weight of S+g on M=0 after adding an affine word. For another e quadratic r let ν(r) minimize the combined weight of r plus an affine word with coefficient three on M=0 and seven on M=1.

Let g and r be the e polars of T and P. On M=0, F₀=A+LQ+S+T and D=S+T+P there. Therefore

    E ≥ 40μ(g)+66μ(g+r)+10ν(r).

For r nonzero the checker enumerates the 32768 homogeneous quadratics, first testing 106 min μ+10ν(r) against the allowance and then all g for each retained r. At b=0 the only possible triples (μ(g),μ(g+r),ν(r)) are (5,1,72) and (7,1,64). At b=1 the only one is (3,3,72). On Q=0 use also the triangle inequality k+d₀≥p₀. Thus E≥k+6p₀+7p₁+6d₁. Minimizing 6p₀+7p₁ over all affine corrections on each y separately and using k≥10μ(g), d₁≥6μ(g+r) now excludes every retained pair.

## The mixed part

Suppose r=0. The e slope of P is affine in y. If nonzero, it is nonzero on at least four of the ten Q=0 labels, since the nonzero words affine on four bits have supports of size four, six or ten there. Call these labels marked.

Every label costs at least 7μ(g) on Q=0 and 6μ(g) on Q=1. Each marked label adds at least 144 or 160 respectively from the weights of P. Indeed the M=0 intersection of an affine hyperplane has size 16 or 20 at b=0 and 12 or 16 at b=1 by the quadratic spectrum. Thus 106μ(g)+4·(144 or 160) must fit. This forces μ(g)=1 or 3 respectively. In both cases the minimizing slope is unique, with the next cost higher by at least 14 or 6, as checked by the six-bit transforms.

On each marked label with M=0 intersection of size a, the sum of the F₀ and D weights there is at least a. Hence its excess above 7μ(g) is at least

    224−4a + 3(a−2μ(g)) = 224−a−6μ(g).

At b=1 this gives at least 190, leaving at most six units, since 1084−318−4·190=6. At b=0 the excess is at least 198, leaving at most 98 units. In both cases exactly four labels are marked.

After fixing a representative for g, the slope of D+S+g on M=0 extends affinely in y, by using D=S+T+P there. If it misses its preferred value anywhere it misses at least eight times, with at least four misses away from the marked labels. These four alone charge at least 4·3·6 or 4·3·14 additional units, impossible. On the marked labels the minimizing slope of D allows weight μ(g) or its complement. Minimizing over the two choices gives the following bound per marked label:

    224−4a + min(4(a−μ(g))+3μ(g), 4μ(g)+3(wt(1−M)−μ(g))) − 7μ(g).

This is at least 200 for b=1, contradicting the budget. At b=0 it is at least 216, hence E≥970. Here g is zero modulo the polar of L, by the six-bit enumeration. Using g=0 on M=0, the preferred slope of D is zero. The e slope of T on M=0 is therefore that of P. Its nonzero support on Q=0 has size four, forcing a single nonzero vector value since the other six labels span a hyperplane. The corresponding affine bit selects four of the six Q=1 points. All such choices are equivalent under permutations of this circuit. The checker tries all 63 nonzero vectors and all 64 systems of constants there. The minimum Δ is 6208, exceeding 32·(1044−970).

Thus no e slope of P survives. Run the checker with Python 3.10 and NumPy 2 or newer.
