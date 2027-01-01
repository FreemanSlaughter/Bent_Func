"""Integer checks for the last three cases of spread.md. No packages required."""
from itertools import combinations_with_replacement
for m in (6,7,9):
    count = zeros = 0
    worst = -10**9
    for odd in combinations_with_replacement((-10,-6,6,10), m):
        h = sum(abs(x)==10 for x in odd)
        A = sum(1 if x in (-6,10) else -1 for x in odd)
        for even in combinations_with_replacement((-8,8),9-m):
            D = odd + even
            S = sum(D)
            for c in range(-24,25,4):
                B = c+S
                if abs(B)>64 or abs(c+8*S)>72 or any(abs(c+8*x)>72 for x in D):
                    continue
                count += 1
                z = int(c+8*S==0)
                zeros += z
                if m == 6: value = 34*A*B+3*B*B+512*h-1280
                if m == 7: value = 7*A*B+B*B+64*h-162
                if m == 9: value = 144*h-A*S+208*z-486
                worst = max(worst,value)
                assert value<=0, (m, D, S, c, value)
    print(m, count, zeros, worst)
