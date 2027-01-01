"""Local bounds for the switched sparse lifts at u=448. No external libraries."""
from itertools import product


def maxima():
    largest = [0, 0, 0]
    flat = 0
    for v, b in product(range(1, 64), range(2)):
        for i, multiplier in enumerate([1, -3, 5]):
            high = []
            for t in range(128):
                y = t & 63
                sign = (-1)**(((v & y).bit_count()+b) % 2)
                d = 2*((y.bit_count()+1)//2)-3
                x = sign*(1-d) + (-1)**(t >> 6)*(1+sign*multiplier)
                if abs(x) >= 6:
                    high.append(t)
            largest[i] = max(largest[i], len(high))
            if i == 2:
                for a in range(1, 128):
                    j = sum((a & t).bit_count() & 1 for t in high)
                    flat = max(flat, j, len(high)-j)
    return largest, flat


result = maxima()
print(result)
assert result == ([1, 17, 69], 52)
