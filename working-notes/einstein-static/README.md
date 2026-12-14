# Instability of a closed Einstein static model

Steffen Rentschler · Research Note 29, revision 3 · 14 December 2026

[Zenodo DOI 10.5281/zenodo.25201815](https://doi.org/10.5281/zenodo.25201815) · [Four-page note](Coupled.pdf) · [LaTeX source](Coupled.tex) · [Reference output](results.txt)

If a static solution exists in the stated homogeneous model with positive moduli-blind radiation, at least one mode grows. Its e-folding time is below 0.21822 curvature radii in units with light speed one. This does not bound the lifetime of a finely tuned trajectory.

Revision 3 proves optimality among monic constant-coefficient second-order operators acting on the two Poisson kernel families separately. It also derives the ceiling (40 + 8√10)/3 for the reflected-axis estimate with unrestricted energy ratios. Neither result claims optimality for the full spectrum.

## Reproduction

From this directory with Python 3, NumPy and SymPy installed, run

```sh
python3 check.py > actual.txt
diff -u results.txt actual.txt
pdflatex Coupled.tex
pdflatex Coupled.tex
```

The check imports static.py. Keep assertions enabled. The 256 seeded matrix examples test the implication from the Hessian bound. They are synthetic and do not establish that a static solution exists. The note includes the model assumptions and the analytic argument. No private drafts are required.
