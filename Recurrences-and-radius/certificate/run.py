"""Run with Python 3.10 or newer. No third-party dependencies."""
if not __debug__:
    raise SystemExit('The checker needs Python assertions enabled. Remove -O or PYTHONOPTIMIZE.')
import recurrence
import upper
import parity
import zero

recurrence.check()
upper.check()
zero.zero()
parity.nonzero()
print('All checks passed.')
