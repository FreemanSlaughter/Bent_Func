# Weight 672 on eleven essential coordinates with a zero nine-flat

Use the [pencil classification](pencil672.md) in degree nine. This note treats P02, P04, P05, P06, P08, P24, P25, P29 and P30. Each has a zero nine-flat and no nonzero period. In particular the coupled free direction used for many [ten-dimensional pencils](p672ten.md) is unavailable. We first take orbits on just the quadratic part along the flat. A bound from intersections of Walsh supports then avoids a full transform for most extensions.

## Cover on the nine coordinates

Write the first two bits as z,u, the label as i=z+2u and the remaining nine bits as y. Let Tᵢ be the residue section and Zᵢ its polar. In particular T₀=0 and Z₃=Z₁+Z₂. By the [phase reduction](phase576.md) we may discard affine terms and write the odd phase as

    q=T+p(y)+z a·y+u b·y+κzu,

where p is homogeneous quadratic with polar P. Independent translation of the odd half by the two label directions changes P by Z₁,Z₂ respectively. As the cross terms a,b and the bit κ remain unrestricted, eliminate these two independent forms from the 36 coordinates of P.

The [data for each model](pencil11_672.json) contain a list of nine-by-nine changes of coordinates and a partition of the 36 pair products. Products are encoded by the sum of the two bit values. Each matrix lists the images of the coordinate covectors. The [cover program](pencil11_672.cpp) checks invertibility and finds a translation tᵢ on each nonzero label such that the given linear change followed by tᵢ preserves Tᵢ pointwise. Set t₀=t₁+t₂+t₃. Then the offsets are affine in the two label bits and give an affine symmetry of T since T₀ is zero. This acts on P by the exterior square of the given covector action, followed by reduction modulo Z₁,Z₂. The translations affect only the terms still to be chosen.

The generating lists were obtained from transvections along y and elementary changes preserving the two alternating forms. For example, in P29 the forms are pairings between the first and second triples of y coordinates and between the first and third triples. A change on the first triple accompanied by its inverse transpose on each partner preserves both. The verifier needs only the pointwise checks. It does not assume the lists generate the full symmetry groups.

The monomial partition orders products so that the first blocks of reduced coordinates depend only on those same blocks under each generator. The program checks this condition directly on each basis vector of the kernel of each projection. Choose partition boundaries near 18 and 27 of the 34 remaining coordinates. In each of the three successive blocks, traverse all orbits under a selection of products of available generators, keeping the earlier blocks fixed. The action on the current block is affine with offset obtained by acting on the fixed prefix alone. Record a transformation to each orbit element and its inverse. Traversing an orbit edge and returning by the inverse of the recorded transformation gives a stabilizer of the representative. Products of some of these stabilizers are used on the next block. A fixed seed makes the selections reproducible. Taking smaller subgroups can duplicate full orbits, which is harmless for a cover. The sum over representatives of the products of the three traversed orbit lengths is checked to equal 2³⁴.

## Cross terms

For fixed P the following vectors may be added to (a,b), allowing κ to change.

* A common translation of the phase in y by h gives (Z₁h,Z₂h).
* Let h be a period of Tᵢ for a nonzero label i. Translate y by h on labels zero and i only. This is an affine change preserving T, since the two labels form a line. In the three cases i=1,2,3 it adds respectively (0,Ph), (Ph,0), (Ph,Ph).

The latter follows by differentiating p and discarding the resulting affine term. Period bases are found by testing the radical and checking the constant difference. Binary elimination gives a complement of the span of these vectors in the 18 cross coordinates. Traverse that complement in Gray order. For P04, P05, P06 and P08 the final y direction has derivative zu in T, checked directly. Translating the phase by it toggles κ without changing any other quadratic coefficient, so use κ=0 there. For all other models use both values.

## Bound from intersections of four Walsh supports

Put fᵢ=Tᵢ+p and sᵢ=za+ub on label i. Write rᵢ for half the rank of Zᵢ+P. At frequency ξ on the nine coordinates the transform of the signed section, **in units of 32**, has magnitude 2^(4−rᵢ) precisely when

    ξ·h = fᵢ(h)+fᵢ(0)+sᵢ·h     for h in a basis of rad(Zᵢ+P),

and is zero otherwise. This is the quadratic Walsh formula. For each nonempty subset of labels stack its equations and eliminate ξ first, leaving only consistency checks linear in (1,a,b). Thus each intersection has size zero or 2^(9−rank) with rank the rank of the ξ columns. This calculation depends on κ only through signs which we now relax.

For λ=0,1,2 and each exact support pattern J on the four labels, take the four magnitudes just obtained, setting entries outside J to zero. Allow arbitrary signs and take their four-point Walsh transform x. Put

    Fλ(J)=max Σ (|xⱼ|−λ)₊.

Only two sign assignments need testing. Multiplying by a signed character leaves this sum unchanged and can make the first three signs positive. This works also with zeros by assigning dummy signs there. If N(J) counts exact patterns, define

    Uλ=Σ N(J) Fλ(J).

The program uses subset inversion on Fλ to compute this sum from the intersection sizes directly. Indeed write Fλ(J)=Σ_{I⊆J} cλ(I), then multiply cλ(I) by the count whose support contains I. The empty coefficient is zero. Therefore the sum of the largest k magnitudes of the full phase transform, still in units of 32, is bounded by

    min_{λ=0,1,2} (kλ+Uλ).                                             (1)

This uses only |x|≤λ+(|x|−λ)₊, so even incompatible maximizing sign choices give a valid bound.

## Applying the bound

Return to the [defect notation](pencil672.md), writing b for the total inactive weight rather than a cross coordinate. For each possible weight A=0,32,48,56,60,64,66,…,124 of the label-zero inactive section, put

    D*=least even integer ≥295+3A/4,    k*=1024+D*/2.

Use 124 also for every larger weight, since the individual cost inequalities have stabilized there. Then D≥D* since b≥A, and e=3c+4z₁ is at least 144. At a fixed λ the bound kλ+Uλ−128−4D on e decreases with D for k=1024+D/2. Thus use (1) with k* and subtract 128+4D*.

Compare this upper bound with the lower bound on e, first from the four separate section costs and then, if necessary, from the joint [pair costs](phase576bounds.cpp). The latter depend only on P and are stored once per representative. If no A works, discard the extension. For all others run the full transform and ordinary nine-flat filter as in [the earlier enumeration](pencil672.md). In the output a histogram entry h.n means n coefficients of magnitude 16h.

The [final check](check_p672eleven.py) independently computes the histograms and verifies four section polars of rank six in every survivor. Apply the two [volume comparisons](p672ten.md) with allowance 246. The smaller test suffices when the retained upper bound on b is below 48 since A=0 is impossible. For identical restrictions of the quadratic mask to y and identical choice of test, all geometric data and the outcome coincide.

## Results

Across all nine models the cover contains 2,490,551 pure masks and 34,762,118 extensions. Just 9,346 extensions require exact transforms. The two volume comparisons exclude them all. **All nine full-dimensional pencil classes are excluded.** This result concerns only cubic residues having a zero nine-flat.

The first two columns of counts are a cover and may include equivalent records. The next column counts exact transforms after (1). All such records pass the ordinary nine-flat filter here. The two volume columns partition those records.

| Model | Pure masks | Extensions | Exact transforms | A=32 only | Full volume |
|---|---:|---:|---:|---:|---:|
| P02 | 44705 | 1258144 | 0 | 0 | 0 |
| P04 | 1127368 | 8959024 | 7848 | 6812 | 1036 |
| P05 | 50504 | 1034096 | 0 | 0 | 0 |
| P06 | 55173 | 1337640 | 0 | 0 | 0 |
| P08 | 44981 | 401174 | 4 | 0 | 4 |
| P24 | 54294 | 2960288 | 0 | 0 | 0 |
| P25 | 308229 | 10772480 | 0 | 0 | 0 |
| P29 | 56263 | 1378288 | 1484 | 1404 | 80 |
| P30 | 749034 | 6660984 | 10 | 6 | 4 |

Run `bash verify_p11_672.sh` with NumPy 2 and GNU C++17 and compare with the [recorded output](pencil11_672_checks.txt). To skip the spectral upper bound and run the ordinary filter on every extension instead, use `bash verify_p11_672.sh --full`. That option increases the exact transform counts and can take much longer.
