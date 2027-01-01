# Biased T at 532, the switching case

Use the coordinates (e,y) and Q=ceil(wt y/2) mod 2, L=e₁e₂, A=[wt y≤2 or wt y≥7], B=A+LQ from [the balanced case](cells532.md). Here q=T on the ten-bit core and R=q+M, with M=Δ_z F. We consider the switching case

    M=L+ℓ,     ℓ=β(e)+v·y,       v≠0.

Write n=wt q and t=wt R. These are 496 or 528, and 480,512 or 544 respectively. We may take

    R=Q+α(e),     q=Q+L+α(e)+ℓ,

where α is affine. Indeed an independent translation of the X half in y changes the y slope of q arbitrarily, leaving that of M fixed. To preserve the sign normalization of Z, multiply both halves by the character given by the change of q as in [the translation argument](tenzero.md). This keeps J fixed and preserves the equation F₀+B quadratic or lower, as well as a zero of X.

Put σ=(−1)^z, χ=(−1)^(α+ℓ), d₈=2⌈wt y/2⌉−5, and define

    Z*=χ(−d₈−2σL),     V=(Z−Z*)/8,      H=V₀+V₁,
    D=(X₁−X₀−4M)/8,

where quotient words are reduced modulo two. The first division is exact by checking the nine possible weights of y. V has degree at most four by the integer coefficient divisibility in orders five and above. D and H are at most cubic. In fact D+H is quadratic or lower. The z difference of X+Z modulo sixteen equals

    4M + 4χL + 8(D+H) ≡ 4ℓ + 8(L+Lα+D+H).

The left side has no degree-three or higher integer coefficients modulo sixteen, and neither does the lift of 4ℓ. Since Lα depends on only two bits this proves the assertion.

Set K=F₀+M+D+LR. Therefore K=A+H plus a quadratic or lower word since F₀=B plus a quadratic or lower word. On R=0 this agrees with the effective correction F₀+M+D. Define

    p=(n+t−512)/2,     k=wt(F₀ on q=M=0),     b=wt(K on q=M=1),
    d=wt(D on M=0),    I=wt(D on q=M=0),     i=wt(D F₀ on q=M=0),
    c=wt(K on R=0) = k + b + I − 2i.

The [biased channel argument](aff528.md) applies unchanged to the z pairs. In particular the active sign parities differ by D for M=0 and by K for M=1. Inactive pairs with M=0,F₀=1 cost 224. For M=0,F₀=0 an inactive D one costs at least 192 over any zero already charged. The signs of the two X slices in the odd test below refer to the first slice and its opposite. On the Z side let W count ones of V at J=0. The sign-adjusted template (−1)^q Z* equals one wherever J vanishes apart from a single position e=11,y=0,z=1 with value −7. Thus each of at least max(0,W−1) exceptional parities costs 192. On X the two active costs apply, and there are (512+t−n)/2 inactive M ones. We require

    224(k+b)+192(d−i)+192 max(0,W−1)+Δ ≤ B(n,t),
    B(n,t)=152n+63232−112·532−16·512−96t,
    Δ=64p−4Σ(|hat U|−16)₊,    U=q(1−M)(−1)^F₀.

Here hats are unnormalized ten-bit transforms. In particular c≤B(n,t)/192 since k+b+d−i≥c. For finer bounds write j=wt(DK on q=M=0)=I−i. Then the first two costs sum to

    224 c + 192 d + 32 I − 256 j.

On M=1, q=1 let S=(−1)^F₀. The pair defect is at least 224K + 4(36−8K−S(X₀−X₁)) by the local inequality in the earlier proof. The expression inside parentheses is nonnegative. Thus for any integer mask w supported on q=M=1 with values in [0,h], the amount

    4 [ Σ w(36−8K) − Σ |hat(wS)| ] / h

may be added to the required charge. This uses only the difference spectrum and follows by Fourier inversion. Both signed tests permit independent affine sign modulations.

## Symmetries of the section tests

Represent y by the even vector w=(y,parity y,0) of length ten modulo complementation, with its last bit set to zero. Coordinate permutations induce linear transformations P of y. They preserve A, which is supported on weights 0,2,8 of w, and the polar of Q. There are also affine versions preserving Q exactly. Permutations fixing position ten already preserve Q. For a transposition of i and ten, follow the permutation by addition of the vector with ones at i and ten, then restore the last bit to zero by complementation if necessary. On the five possible even weights, this operation preserves Q and changes A by exactly Q(1+wᵢ). Composition therefore changes A by Qλ for an affine λ.

In the tests with K=A plus section quadratics, write Qλ=Rλ+αλ. The first term is zero on R=0, and gives only a character modulation on R=1. The second term is affine on each section, with slopes summing to zero. Hence the actual polar orbit is preserved, as are the weight c and the absolute transforms in use. The induced changes to M preserve its form. All permutations of the four labels are affine and change L by an affine word. We may choose α to be zero, one coordinate, or one, then order the corrections inside identical α levels when the remaining constraints are symmetric. Where W is bounded using the original J, we take that bound before reducing by any symmetry that could change J.
