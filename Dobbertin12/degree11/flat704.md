# Two independent slopes at weight 704

**Result.** Take any of the 221 nine-coordinate models in the
[boundary](boundary704.md) and [high](high704.md) families. Write
T for its extension by two period bits y,z, A for its cubic part
and consider a phase

    q = q₀(x)+yλ(x)+zμ(x),

up to affine terms, where x has nine bits and λ,μ are independent
linear forms. If the mixed coefficient of B on y,z is zero, this
phase is impossible. Both possibilities for the restriction P of A
to ker(λ,μ) are covered. For the case of
nonzero mixed coefficient see the [rank proof](rank704.md) and [exceptions](exceptional704.md).

## A bound on exceptional cubic slopes

On the nine core bits, T has weight 176 and A needs all nine bits.
Every six-flat contains at most 52 points of T with one exception.
For model b70 a single six-flat contains 56 points and every other
six-flat contains at most 48. In all other models at most two six-flats
contain more than 50 points. The [verifier](flat704.cpp) checks
these statements, absence of a linear factor of A by exterior
multiplication, cubic support dimension, the hyperplane minimum
of at least 64 and the vanishing of the third divided power of A.
It enumerates the 788,035 three-dimensional normal spaces by greedy
least representatives and takes all eight signed sums of the Walsh
coefficients. From this directory run

    g++ -O3 -std=c++17 flat704.cpp -o /tmp/flat704
    /tmp/flat704

For a cubic or lower word X on nine bits put h(X)=wt((1+T)X).
Call X trivial if X=0 or T. We claim that h(X) for a nontrivial X
is at least 12, with at most two cosets modulo T below 14, except
on b70 where one coset has value eight and the rest have at least 16.

Indeed, for h(X)<16 the two nonzero words X and T+X have total weight
176+2h(X)<208. By [Kasami–Tokura](cubicfactor.md), either one is a
minimum word, or both weigh 96. A minimum word is a six-flat, giving
the claim. The second possibility would require intersection eight.
Each weight-96 word is a product of an affine factor with a sum of two
paired products on four further affine coordinates. Their two supporting
five-spaces of linear forms span all nine bits, so meet in one line.
On fixing the shared bit the other coordinates of the two words are
independent. Each pair of conditional weights on the respective four
remaining coordinates is (0,6) or (2,4), in either order. For the
first case the shared bit is the factor up to a constant. Otherwise
on the active factor half the rank-four quadratic splits into two
three-bit sections of weights two and four. The intersection is the
dot product of the two conditional weight pairs and cannot equal eight.

## Cost of three levels

Use the notation and bounds from the [period argument](period704.md).
Here the phase Walsh coefficients are multiples of 32 since summing
over y,z selects a seven-bit section and multiplies its transform by
four. That section is cubic, so each coefficient is divisible by eight.
The third divided power vanishes, hence again e≤680 and e+3b≤684.

Write B=B₀+yE₁+zE₂. Its two slopes are cubic or lower. The yz
coefficient of C is λμ plus an affine word. Unless c≥256 this is
the indicator of one of the four levels of λ,μ. Its fibres cost at
least 128. On each other level C is affine in y,z, with slopes F₁,F₂.
Every core point with a nonzero slope pair costs two in c.

From the integer expansion of B,C the slopes have the form

    Fᵢ = Eᵢ + νᵢ q₀ + Rᵢ,    ν₁=λ,   ν₂=μ,    deg Rᵢ≤2.

This follows by pairing the mixed term yλ or zμ with the core
monomials in Ψ(q). On the three levels the ordered pair of cubic
parts of the slopes is a constant pair plus (λP,μP).

## Nonzero restriction

Assume first that P≠0. Then these
three pairs are distinct. At least two levels have a nonzero cubic
slope and each such level costs at least 2·16. Thus c≥192 and b≤36.

Each inactive point with a nonzero pair of B slopes costs two. Hence
b≥h(E₁)+h(E₂)+h(E₁+E₂). If none is trivial these are three distinct
nonzero cosets modulo T, forcing b≥12+12+14=38
or b≥8+16+16=40 on b70. Thus some nonzero combination is trivial.

### Spectral penalty

Suppose first both Eᵢ are trivial, or just one nonzero combination
is trivial. In the latter case take it as E₁ by changing the y,z
basis. This can change the linear coefficients of C by its yz term,
which is quadratic and can be absorbed into Rᵢ. For a trivial Eᵢ,
write its slope as

    Fᵢ = (νᵢ+εᵢ)q₀ + R'ᵢ,     deg R'ᵢ≤2.

On levels with νᵢ+εᵢ=0 the same quadratic part occurs. If nonzero,
this slope has weight at least 32 there and at least 16 on every
other level under consideration, exceeding (226−128)/2=49. Thus
R'ᵢ is affine on the levels. If both B slopes are trivial, at least
two of the three levels have a slope equal to the phase plus an
affine word. With only one trivial combination there is at least
one such level and the other nonzero cubic level still costs 2·16.

For each of these selected levels let δ be the affine distance of
its seven-bit phase. Its contribution to e is at least 6δ, with
δ≥16. Also x=16−δ/4 is the largest absolute phase coefficient on
this level in full Walsh units of 32. Each coefficient occurs four
times as the two dual level bits vary.

If p=0 the cap e≤1920−4D used x≤x²/2 for each nonnegative even
magnitude. Even a single occurrence of the peak costs another
x²/2−x in this bound. Thus a selected level costs at least 156
since 6δ+x²/2−x is increasing from 156 for δ≥16. The 128 odd fibres
cost 384 already. Two selected levels give 384+312>680. With a single
trivial combination the two other B slopes give b≥16 and D≥322, so
384+156+96>1920−4·322.

For p=1024 the bound e≤579 forces c≤193, so every selected level
must have δ=16. On any of its peaks x=12. In the [spectral
inequality](../spectral/cubic.md) the unused slack for a peak
with support flag j is

    (x² + 4j − (x mod 2) − 4jx)/4 ≥ 25.

This already contradicts e≥576. The p=2048 bound e≤323 is smaller
still.

## Zero restriction

Suppose P=0. The phase on each of the four levels, with y=z=0,
is now quadratic or lower on seven bits. Write its polar as Uᵢ and
the rank as 2kᵢ. The four Uᵢ are distinct. Indeed the cubic part
takes the form λV+μW+λμL in coordinates adapted to the levels,
where V,W are two-forms in the seven other coordinates. A dependence
of V,W would give A a linear factor.

A rank-2k section has 2^(2k) absolute Walsh coefficients of
magnitude 2^(7−k), the others zero. Each is multiplied by four
and repeated four times on the full phase spectrum. Using the
[correlation bound](../spectral/cubic.md) with D≥310 gives

    384 ≤ e ≤ 64 Σᵢ 2^kᵢ − 1368.

Thus all four ranks are six, or three ranks are six and one
is four. In the latter case e≤424 and c≤141.

Consider C₀, the restriction of C to y=z=0. On each level C₀ has
degree at most four and fourth part K+Γ(Uᵢ), with Γ the divided
square, by the [integer lift](b21_672.md). The four-form K is
common to all levels. To see this, restrict Y₁ and the phase
sign to each level. The order-four coefficients of Y₁ divided
by four have common parity on parallel flats, and the quadratic
phase contributes just the products of disjoint pairs.

The divided squares of distinct rank-six polars are distinct.
Contraction of Γ(U) along h is (ιₕU)∧U, nonzero outside the radical
as seen in symplectic coordinates starting with h. Thus Γ(U) gives
the radical, and one can descend to six dimensions. There the
complementary four-index Pfaffians give the inverse matrix of U
because its Pfaffian is one. Equivalently this identity holds on
three standard pairs by inspection and is invariant under basis
change using the unique nonzero volume form. Also Γ of a rank-four
polar is a four-volume and has larger radical. Thus at most one
of the four fourth parts can be zero.

A level among the three affine-fibre levels with nonzero slope
pair costs at least 2·16 in c by the cubic minimum. On a level
with both slopes zero, any nonzero fourth part of C₀ costs at
least 4·8, by the quartic minimum. At least two levels therefore
cost 32 each beyond the 128 odd fibres. This gives c≥192, excludes
the rank-four case outright and gives b≤36. By the same three-coset
bound as above, at least one nonzero combination of E₁,E₂ is trivial.

If the common cubic pair of the slopes is nonzero, all three levels
cost at least 32 each. Then c≥224 and b≤4, forcing both Eᵢ trivial.
But each Fᵢ then has degree at most two on the levels, a contradiction.
Hence both slopes are quadratic or lower there. Any nonzero slope
pair now costs at least 2·32. There can be at most one such level.

If there is exactly one, at least one of the other two pays 32 for
its fourth part. Again c≥224, so both Eᵢ are trivial. Choose i so
νᵢ distinguishes the two zero-slope levels. The restrictions of
Fᵢ=(νᵢ+εᵢ)q₀+R'ᵢ would force the common polar of R'ᵢ on these levels
to be both zero and rank six. If no slope pair is nonzero, take a
trivial combination and use it as the first slope. Its corresponding
nonconstant label takes both values among the three levels, giving
the same contradiction.
