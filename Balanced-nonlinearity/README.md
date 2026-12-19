# Balanced nonlinearity and rotation symmetry

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Read the six notes](followup.pdf) or start with the [overview](overview.md). The notes give proposed analytic proofs and state the remaining gaps. The unrestricted twelve-variable maximum, the eleven-variable radius and the general Stănică–Maitra conjecture remain open in this work.

- [Degree bound with sharp twelve-variable example](balanced/degree.md)
- [Changes on a nine-flat](flat/nine.md)
- [Additional quadratic residue exclusions](balanced/quadratic-slices.md)
- [Hyperplane counts in eleven variables](b1/hyperplanes.md)
- [Joint counts for the seven hyperplanes](b2/slices.md)
- [Rotation-symmetric bent functions](rotation/rotation.md)

## Reproducing the checks

With Python 3.10+ and assertions enabled, run the following from this directory.

```sh
python3 -B check.py
```

The expected transcript is [checks.txt](checks.txt). Python uses only the standard library. The numerical checks verify selected steps, witnesses and small instances. They are separate from the proofs. The draft has not been peer reviewed or formally verified. Priority has not been established.

To rebuild the PDF with Bash, Python 3, Pandoc, XeLaTeX and the fonts and packages in meta.yaml, run `bash render.sh`.
