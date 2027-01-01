# Balanced rank six, the two-dimensional linear star

Use [the balanced variation bounds](bal6vary.md). Let the two matrix images both be the linear star

    y(a₁w₁+a₂w₂),

where a₁,a₂ are independent affine forms of x. For F take a as the two class parameters, for J these differ by a constant. Use the same internal coordinates for both. The two baselines are twelve and six, with J costing at least sixteen by [the quartic surcharge](star6.md). No variable outside the three indicated w coordinates is needed. Indeed a nonzero coefficient in J outside them costs at least four beyond twelve and the matching F coefficient at least 12/8 if the J coefficient has weight 32. A J coefficient of higher weight adds at least six. Both contradict the ceiling. If the coefficient vanishes in J then a nonzero one in F adds at least 28/8.

Work now in units of 1/224 of the s used there. After the baseline eighteen the allowance is 1200, of which J must spend at least 896. For each F class use four remaining x coordinates r and the coordinate z. By a symplectic change of basis one may take, up to classwise constants in T,

    T=z+r₁r₂+r₃r₄,  or  T=z+r₁r₂+a₁r₃+a₂r₄.

Indeed the two class forms either pair nontrivially under the inverse symplectic form or are mutually orthogonal. An affine shift in z removes all remaining affine terms. A classwise constant in T can be absorbed by a constant shift in z within that class without changing the quadratic parts of any linear coefficients.

## Scalar bounds

On a fixed class the coefficients on w₁,w₂,y have quadratic parts I,J',K in the five coordinates r,z, common across all classes and both functions. In the zero class use all seven nonzero scalar combinations of these three coefficients, retaining multiplicities even when some vanish. At a nonzero class only the linear combination on the radical (a₂,a₁) of the w₁,w₂ coordinates matters. Thus the three polar parts there are I,J',I+J' in classes with a₂+2a₁ equal to 1,2,3 respectively (choose the r₃,r₄ order accordingly). There is no affine correction from the displayed products along those radical directions.

For any scalar component on the five-bit class let j be the least weight over all affine additions. In J, charge 14j at the zero class and 28j at each nonzero class for its relevant components. This follows by counting each nonzero vector four times in the seven scalar combinations. For F write b,c for counts of scalar ones on T=0,1 on its class. Its inactive charges are 14b and 28b by the same argument. To augment them use (2) at frequency zero on all active cells with zero label. Write n₀,n₂ for their counts at ranks zero and two. Then β=1,1/2 respectively on these cells. For any integer l from 2 to 8 the added charge is at least

    4(17−l)n₀ + 4(8−l)n₂ − 1024/l

by 32√n≤ln+256/l. Starting with n₀=16,n₂=48, the loss per active scalar one is therefore (17−l)c at the zero class and 4(8−l)c elsewhere. Subtracting the inactive charges from the loss gives quantities to maximize over all affine corrections. These bounds may use different corrections for each scalar and inequality.

[check_star2bal.cpp](check_star2bal.cpp) compares these necessary conditions. The ten binary bits of a polar are in lexicographic order of the coordinate pairs in r₁,r₂,r₃,r₄,z. The program considers all I,J',K, using K least in its coset modulo I,J' since only the multiset of seven combinations occurs in the checks. It also skips I,J' when the J charges on the three nonzero classes alone exceed 800, since half that cost is seen again among the seven zero-class charges. The first T form has no survivors. For the second there are thirteen rows:

* I=J'=0, K=1.
* (I,J')=(0,1),(1,0),(1,1), and K=0,8,64,72. For K nonzero in this row the J increase is at least 1120.

## A common frequency

At the zero class, the three polars use only r₁r₂,r₁z,r₂z. After substituting z=r₁r₂ each label is affine or differs from an affine form by r₁r₂. In the latter case it has at least four ones. We first examine whether these labels can be nonzero on T=0.

For K involving z the remaining allowance is 80, whereas four ones cost 224, proving this. In the other cases each nonzero polar equals r₁r₂. If any zero-class component is nonzero on T=0 it must have exactly four ones, since eight cost too much and a quadratic of this type has weight four, eight or twelve. On the four positions of its support on T=0, the corresponding active values equal the prescribed polar bit, since a polar of 1 forces z coefficient zero and a polar of 0 forces z coefficient one to achieve weight four. Every component zero on T=0 is either zero or T as its polar prescribes. Thus the active labels coincide with the prescribed polar bits on at least four positions. Indeed the weight-four components must be identical on T=0 since two independent components would have union at least six, more than the allowed five. On T=1 take the four positions where that common component is one. In this situation at most 80 remain, so every linear label on the three nonzero classes is zero on T=0 by the same weight-four minimum. If none of the zero-class components was nonzero on T=0, all sixteen active labels coincide there for K=0 or 1.

More generally, the active zero-class labels agree with a frequency ξ on at least eight positions for K involving z. The two w₁,w₂ bits of ξ are exactly I,J' taken as bits; only the y coordinate can vary. For K=0 or 1 these same bits give the label on at least four positions by the preceding argument. On every nonzero class with no inactive error, the affine or quadratic scalar of polar 0 or 1 vanishing on T=0 is respectively 0 or T. Thus all sixteen active cells there have β=1/2 at this same ξ. A nonzero class with any error has at least four, but in fact a nonzero class with exactly four still has the desired label on at least four active positions. Indeed a weight-four scalar has either polar 1 and z coefficient zero or polar 0 and z coefficient one, giving the required label on those same four positions of the opposite graph.

If no zero-class error occurs and K=0 or 1, the sixteen zero-class cells and at least 24 matching nonzero-class cells suffice. At most two other classes can have errors. With two, at least 224 of the allowance are spent, and (2) gives an extra 4(18(16+12)−64√40)>80. With at most one, at least 32 nonzero-class cells match, and 4(18(16+16)−64√48)>304. With a zero-class error the four plus 48 give 4(18(4+24)−64√52)>80. For K involving z the eight plus 48 give 4(18(8+24)−64√56)>80. Thus no row is possible.
