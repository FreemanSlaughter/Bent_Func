# Excluding residual rank six on a varying plane at weight 1088

Use the prices of [the varying comparison](mv8.md). By [the plane exclusion](planeoff1088.md) F reaches zero. Suppose the residual polar Q on each six-bit class is nonsingular. There are 28 active points on one class and 36 on each other class. The following argument uses the nineteen rows returned by check_mv8.py with d=2, r=3, h=1, F offset zero and either J offset. To print these run

    python3 -c 'from check_mv8 import main
    for j in (0,1):
        for row in main(2,3,1,j,0): print(row)'

In rank-pair notation 03 is affine and 30 means polar Q. Write the F matrix term as w(yu+xv) with class bits x,y. Use labels M for F and L for J.

## Local prices

On a nonzero matrix with radical polar Q and residual label polar dimension at most two, choose paired coordinates and add them to the radical variable so one paired label has zero polar. Thus the paired discrepancy D has top C₃. The J price increases by at least 14 beyond the minimum radical price, since (1+λ)D has full degree six and hence at least one error on λ=0. On a J class with affine radical and polar dimension two containing Q, add at least 56. A nonzero affine label costs 224 and otherwise D has nonzero top C₃+QS by the odd-sum test of [the line proof](off1088.md), giving at least four errors.

For F with radical of polar Q, the price above the inactive matrix baseline is at least 56. A departure of λ from T costs at least 5·32=160. When λ=T, nonzero parity of P anywhere on the active class costs at least 6·12 since it is affine there. Otherwise use the paired coefficient D+TH as in the line proof. Its top C₃+QS is nonzero. Each inactive one costs fourteen and each active one costs fourteen too, since there are at least two P points and no active frequency price here. Thus four ones suffice. The bound increases to 112 if S is zero or Q since a quartic with top C₃ weighs at least eight.

## Rows with two F radicals of polar Q

Sixteen rows have F list 03,30,30. The printed charge above the matrix baselines and zero-class floor for F is 180 if the zero class has 28 active indices, 140 otherwise. Replace that charge by at least 308 as follows.

If K varies within classes, each Q class costs at least 72 by the affine parity test or the departure price. The zero class adds at least 72 in parity. The remaining affine class costs at least 140 by the scalar comparison. Thus the replacement is at least 356. For K constant on classes, if a Q class has λ≠T the replacement is at least 160+56+140=356. If K=0 on a Q class or the zero class when both Q classes have λ=T, the parity charge there is at least 168, also sufficient. Otherwise K=1 on all classes by affinity. On the affine class with n active points the minimum of 7p+11(n−q) is at least 196 by the scalar list (p,q are inactive and active counts of λ). Thus the price is at least 196+2·56=308.

This alone excludes all five rows with J missing zero, whose starting prices are at least 3176. In the J reaches zero case, dimension two adds 56+2·14 on J by the local tests. For zero-class active sizes 28 and 36 the starting prices in that dimension are at least 3064 and 3080 respectively. This suffices in both cases.

The dimension-one rows start at 3008 and 3024. On class zero of J add at least 28. Indeed another nonzero affine component raises the label union to at least (32+28+28)/2=44 instead of 28. Otherwise multiplying B by the complement of the single scalar of polar Q gives at least one constant error. On class zero of F add at least 28 too. Unless the labels are a fixed nonzero vector times T, an affine departure in the label with polar Q or a nonzero affine label gives at least twelve mismatches with T or twelve inactive label ones, costing 168. Otherwise the same degree-six argument gives a constant error. Together with 28 for the two Q classes in J these increases exclude the replacement price 356. Using 308 there are at most 44 spare units.

Choose coordinates so M_u has polar Q and M_v,M_w have zero residual polar. On the two F classes x=1 the paired coefficient on vw with u=0 uses

    H=U+M_v+M_w,    U=(X_{vw}+4x)/8 modulo two.

On the J zero class put Y=Z_{vw}/8 modulo two at u=0 and Y' likewise at u=1. By Walsh divisibility, Y,Y' have the same residual polar as U on either F class, since the degree-four coefficients of X+Z are divisible by sixteen. Here the J and F zero classes need not coincide. The J zero class has a single label R of minimum weight 28, since another affine component or the larger weight would exceed the allowance. On the 36 zeros of R the summed weights of Y,Y' are at most nine. Indeed each B error there covers two values, but after the first costs 28 and every uncovered one costs six as in [the line argument](off1088.md#coupling-with-the-odd-half). Their affine difference is zero since a nonzero affine has at least sixteen ones there. Thus Y has at most four ones there. Unless Y is zero or R, it has at least six, since wt(Y)+wt(Y+R)≥16+24 by rank subadditivity and the quadratic minima. Consequently H has polar zero or Q. The two 56 charges for F now become 112, a contradiction.

## Three remaining rows

The row priced 3256 with F list 03,12,12 fails by the extra 56 on the affine J radical, since the common polar plane contains Q. The last two rows have all F and J radicals affine, with prices 3200 and 3216. The J labels L_u,L_v vanish on its zero class by the union bound above. On each nonzero class the affine radical vanishes since a nonzero one costs 224 instead of 112. By the [two-bit shear](mv8.md) clear L_u,L_v, so M_u,M_v are globally affine and must vanish on the F zero class by the inactive bound above. They are therefore constant on each class.

The printed F nonzero-class price is the sum of 5n over those classes, directly by the scalar check. Each radical λ is now constant on its class. Choosing one costs 7(64−n), an increase of 112 or 16 for n=28 or 36. Choosing zero costs 5n and adds at least 48. Indeed any nonzero parity costs at least 72, and otherwise D+TH has nonzero top C₃+QS since the paired labels have at most one polar. Each of its at least four ones costs at least twelve. Thus the three classes add at least 48. The 28 additional units on the J zero class already proved in dimension one bring this to 76, exceeding both allowances.
