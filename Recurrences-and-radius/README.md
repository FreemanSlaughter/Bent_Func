# Two recurrence counterexamples and a relative covering radius

Read [the paper](proofs.pdf) for the mathematical arguments. Page 1 gives the cyclic counterexample and its generalization. Pages 2–3 treat the finite-field recurrence. Pages 4–9 give the proposed computer-assisted proof of the relative covering radius of RM(5,9) inside RM(6,9).

| Question | Result | Proof |
| --- | --- | --- |
| [Castro–Medina–Stănică, Conjecture 2](https://faculty.nps.edu/pstanica/research/2018AAECCLinRecWalsh.pdf) | The cubic case gives 18 against a prediction of 10. Every degree fails infinitely often. | Analytic |
| [Yang–Hong–Xu, Conjecture 4.2](https://doi.org/10.3934/math.2020294) | The symmetric cubic example has discrepancy $q^3(q-2)$. | Analytic |
| [Dougherty–Mauldin–Tiefenbruck, §9](https://arxiv.org/abs/2106.13910) | The proposed relative radius is 32. | Computer-assisted |

[Manuscript source](proofs.md) · [Checker](certificate/run.py) · [Expected output](certificate/checked.txt)

## Reproduce the arithmetic

From this directory, run the following with Python 3.10 or newer, with assertions enabled.

```sh
python3 -B certificate/run.py
```

The checker uses only the standard library and the two data files included here. No downloads are needed. The final line should read “All checks passed.” The full expected transcript is in `certificate/checked.txt`.

- `recurrence.py` checks the small counterexamples by direct enumeration. The general arguments in the paper are by hand.
- `upper.py` checks the 349 upper-bound examples and the change of basis for class 301.
- `orbit.py` and `sieve.py` generate the nonzero projected supports and possible lists of pairs. `zero.py` handles the zero projected weight. `parity.py` solves the remaining binary linear equations and checks the last moment in every case.

The lower-bound enumeration can be repeated independently of the upper-bound data by running `python3 -B certificate/zero.py` and `python3 -B certificate/parity.py`. Together they test all 724 reduced cases. The counts refer to projected configurations, which can have many completions.

## Data and scope

`certificate/orbits.txt` contains the 349 rows marked ` h=` in the [Brier–Langevin classification](https://langevin.univ-tln.fr/project/cubics/classification.txt). Completeness of that classification is an external input for the upper bound. In `certificate/witnesses.txt` the first integer on each line is the class number. Subsequent decimal integers encode points of the binary nine-dimensional space, with coordinate 1 in the least significant bit. Repeated points cancel in pairs. The checker recomputes every moment of degree at most three.

This AI-assisted research draft includes an executable finite verification. It has not been peer reviewed. No claim of publication priority is made. It does not establish the unrestricted covering radius of RM(5,9). References to the three conjectures appear in the PDF.

## Optional typesetting

The source is `proofs.md`. The included `render.sh` rebuilds the PDF using Pandoc, XeLaTeX with the packages specified in `meta.yaml`, pdftotext and a Python 3 executable named `python`. Typesetting is separate from the verification.
