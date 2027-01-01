"""Repeat the projection comparisons at 556. See gap556.md."""
from check_vary552 import flats, projection, signs

for b in (232, 260, 264):
    flats(b, 556)
projection(260, 6, 4, [636, 596, 580, 476, 500], 556)
projection(260, 6, 6, [1636, 1412, 1372, 1292, 1596], 556)
projection(264, 4, 4, [680, 600, 584, 520, 680], 556)
projection(264, 4, 6, [1640, 1432, 1384, 1432, 1640], 556)
signs()
