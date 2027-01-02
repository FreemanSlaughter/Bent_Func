# Four-bit fibres and a sharp moment test at weight 728

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

In the [high list](high728_models.txt), indexed from zero, **row 3 requires b≥26 and D≥340**. For **row 9** there is exactly one inactive support of size ten consistent with the polynomial equations on B. This is a limitation of those equations alone, with no claim about the existence of the Walsh pair.

## Row 3

Suppose b≤24. In each of the coordinate masks 330,338,340,354,356,404,420, write y for the four selected coordinates and x for the other seven. Every monomial of T uses at most one selected coordinate. Thus T=g(x)+F(x)·y with F quadratic or lower. In the [integer expansion](b21_672.md) B=R(T)+G, the sum R(T) of pair products of distinct monomials has degree at most two in y, and G has total degree at most four. A full fibre is one with g=0 and F=0.

For each mask there are at least 37 full fibres, so the fourth part in y of B vanishes. Identify its third part with a vector M(x) of four affine functions using complementary indices. If M is nonzero then it is nonzero on at least ten full fibres by the [affine minimum check](fibres_high728.py), costing at least twenty. On a proper inactive hyperplane the restriction has a nonzero cubic term exactly when F·M=1, by taking the normal as first coordinate. Since F·M has degree at most three on seven bits, a nonzero value would give at least sixteen more points. Thus F·M vanishes identically. Solving these linear equations leaves a space of dimension at most seven. Every nonzero member costs at least 44 on full fibres, giving M=0 for each mask.

Now take mask 420 with y coordinates of masks 4,32,128,256. The quadratic coefficients of B in y are

    Fᵢ Fⱼ + Qᵢⱼ(x),     1≤i<j≤4,

where Qᵢⱼ are the corresponding coefficients of G. If one selected coordinate outside the pair can be replaced by an x coordinate while retaining an admissible mask, Qᵢⱼ is independent of that x coordinate. Otherwise G would contain a term with three or more selected coordinates in the replacement mask, just excluded. The replacements 404 and 356 leave 133 binary unknowns in the Qᵢⱼ.

Use the [leading part test](h80_ff704.md) at each x. For vanishing of the quadratic part on a full inactive fibre require all six coefficients to vanish. On a proper inactive hyperplane require the exterior product of the quadratic part with F to vanish. These are linear equations on the 133 unknowns. A nonzero quadratic part costs at least four points on a full fibre and two on a proper inactive hyperplane. The [checker](fibres_high728.cpp) processes the full fibres first. At each label either impose the equations or pay the minimum cost, skipping the payment branch when the equations are already implied. With budget 24 no assignment survives. Since (1+T)B has degree at most nine, its weight b is even. Hence b≥26 and the defect inequality gives D≥340.

## Row 9

At equality b=10 the [moment ranks](full704.md#the-residue-side) are r=8 and h=9. The affine evaluation dimension d must be nine because d≥h and 2d−r≤b. Thus every affine equation in the left kernel of the pairing against quadratic evaluations vanishes on the inactive support. In zero-based coordinates these are the equations x₁=x₄=0 and x₆=1.

Only 136 inactive points remain. Requiring R(T)+G=0 at all other inactive points imposes a consistent system of rank 541 on the 562 coefficients of G. The resulting restrictions to the 136 points form an affine space of dimension nine. Enumerating these 512 words gives one word of weight ten and all other weights at least 58. The equality support in integer coordinates is

    704, 960, 1344, 1472, 1732, 1761, 1765, 1868, 1888, 1900.

The kernel equations here were deduced only in the equality case, so the second weight in this calculation gives no general gap above ten.

Run `bash verify_fibres_high728.sh` with NumPy 2 and GNU C++17 for the [transcript](fibres_high728_checks.txt).
