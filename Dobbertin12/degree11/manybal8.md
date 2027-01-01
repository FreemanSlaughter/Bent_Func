# Weight 1024, affine cells with at least two independent polar components

Use the [affine-cell notation](many960.md), now with v=(w,z), two w bits, T=q(x)+z and q the sum of four pairs. Let S be the set of x where the two w components of M vanish, s=|S|. Let e count the points in S with A+q M_z=1. The inactive contribution is (256−s)/4+e/2. As before, denote by f this contribution plus active and correlation charges, so j+f≤3128/28.

Let I_a be the half-rank of a·M, for three-bit masks a numbered with z the high bit. Put b=(1/4)Σ 2^(I_a) over a=4,5,6,7. We claim

    f ≥ 64−s/4 + max(0, (16s−128√s)/56, (16s−128b)/72).

On S take the sum of active w means of gX with g=(−1)^F. Each missing unit below 18s costs 1/56 since each active cell has four points. Only w frequency zero matters. For z frequency one let m count nonzero coefficients of X. The term is bounded above by 8√(ms) by Cauchy and Parseval using normalized coefficients 0,±1/2 of X. These m frequencies cost at least m/7 in correlation loss since the T sign has normalized magnitude 1/16 there, and X and Z have disjoint spectra. Thus their net contribution before division by 56 is at most 8√(ms)−8m≤2s. At z frequency zero one has at most 128√s by the same argument without a correlation charge.

Alternatively replace the active g on S by (−1)^(M_z), losing at most 36e from the full sum. Now the frequency-zero term in z is at most 128b, since the replacement multiplied by the indicator of S is the average of the four quadratic signs of a·M for a=4 through 7, each with normalized Fourier absolute sum 2^(I_a). The z frequency one argument still applies. Combining e/2 with the nonnegative net charge at least (16s−128b−36e)/56 proves the claim, by taking the latter inequality with weight 7/9.

The [check](check_manybal8.py) enumerates I with I₀=0 and I₁≤I₂≤I₃, permissible by changes on w. For polar dimension r the number of zeros is 8/2^r, so I₂>0. Impose the rank triangle inequalities. Write m(i)=128−128/2^i. By counting the three w projections,

    s ≤ 256−(m(I₁)+m(I₂)+m(I₃))/2.

Use this upper bound in the claim, since each alternative for the full expression decreases for s≤256. For j use the sum of m(I_a) over all masks divided by eight, by counting each nonzero L four times. Also use each [two-component bound](many960.md) and j≥46. The resulting lower bounds for j+f are at least 14148/125 for r=2 and 1064/9 for r=3. Both contradict the ceiling.
