"""Regenerate the symmetry action and phase screen at the 696 boundary."""
import subprocess

from check_boundary680 import model
from check_680 import check_rank, write_screen
import check_high656hi as phase

assert __debug__
T = model()
check_rank(T, 4)
phase.W = 696
phase.write_model('a', T)
with open('gena.in') as source, open('ca', 'w') as output:
    subprocess.run(['./cuts', '696'], stdin=source, stdout=output, check=True)
write_screen('a', T, 310, 13, 7)
