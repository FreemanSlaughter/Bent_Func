# A coupled fourth-order obstruction for twelve variables

Let f be balanced on twelve bits with Walsh coefficients divisible by 8 and of magnitude ≤72. Suppose Y=W/8 has nonzero linear parity, normalized to c in coordinates (a,c) on the frequencies. Assume r(a)=(−1)^{q(a)} is a quadratic phase with Y(a,1)≡r(a) mod4 and rank(q)=2j. In degree ≤8 the linear parity case is automatic if Y mod2 is not zero, and the quadratic-phase condition is automatic. Indeed the order-two coefficients of Y are half-sums of signs on 10-flats and its order-three coefficients are sums of signs on 9-flats. Every restriction to such a flat has even weight in degree ≤8, so these coefficients are divisible by two and four, respectively. If Y is everywhere even then |W|≤64, contrary to Parseval and W(0)=0.

Put Y_i(a)=Y(a,i). On c=0 the possible Y0 are even in [−8,8], on c=1 the possible rY1 are −7,−3,1,5,9. In particular
  d0 := sum(1−Y0²/64), d1 := sum(1−(Y1−r)²/64)
are nonnegative. Inversion and Parseval give
  d0+d1=(2 sum rY1−2048)/64 ≤ 32(2^{j−1}−1).
Indeed for v=(sign f(x,0)−sign f(x,1))/2, we have Y1=hat(v)/4 so sum rY1≤2048·2^j/4.

Let T=(Y0/2) mod2. It is quadratic since the order-three coefficient of Y0 mod4 is the same as that of Y1, which is zero by the phase hypothesis. Higher coefficients are multiples of four, by expansion of Walsh characters (order-j coefficients of Y are divisible by 2^{j−2} for 2≤j<12, with the order-twelve coefficient divisible by 512). If T≠0, then its support has size at least 512 and d0≥512·(1−36/64)=224. Equality at j=4 cannot hold since Y0(0)=0. Thus j≤4 forces T=0.

If T=0 put H0=(Y0/4) mod2 and H1=((Y1−r)/4) mod2. Then
  d0+d1 ≥ (3/4)(wt(H0)+wt(H1)) ≥ (3/4) wt(H0+H1).
Indeed each one of H0 corresponds to Y0=±4, each one of H1 corresponds to rY1=−3 or 5. The quartic terms in Y1 and Y0 coincide modulo eight because a coefficient involving c and four additional coordinates is divisible by eight. Consequently H0+H1 equals the divided square C_j of the quadratic q up to degree three. If j=3, the quartic lemma in ../lift/reduction.md on each six-dimensional coset gives wt(H0+H1)>32·4=128, contradicting d0+d1≤96. For j=2, the quartic part is nonzero so wt(H0+H1)≥128, contradicting d0+d1≤32. Cases j≤1 follow from d0≥1.

For j=4 the same lemma gives wt(H0+H1)≥8·44=352, contradicting d0+d1≤224. Thus all j≤4 are excluded. For j=5 and T=0 we obtain wt(H0+H1)≥2·232=464, so d0+d1≥348. This means v agrees closely with the sign of hat(r) on its support S of size 1024. Indeed with e counting zeros on S plus twice the disagreements there, d0+d1=480−e/2, so e≤264. The case T nonzero does not follow from this estimate.
