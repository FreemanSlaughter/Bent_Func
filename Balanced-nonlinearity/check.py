"""Run the supplementary checks with the standard library."""
from pathlib import Path
from runpy import run_path
if not __debug__:
    raise SystemExit("Python assertions must be enabled.")
here=Path(__file__).parent
for path in ("balanced/check_degree.py", "balanced/check_moments.py", "flat/check_flat.py",
             "b2/profiles.py", "rotation/small.py"):
    print(path)
    run_path(str(here/path),run_name="__main__")
print("All checks passed.")
