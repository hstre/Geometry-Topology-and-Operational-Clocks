# Geometry, Topology and Operational Clocks

**Steffen Rentschler · Research manuscripts and computational checks · 12 December 2026**

What can a local measurement miss? In the Klein-bottle papers, a half-translation fixes two vector zero modes yet changes the integral flux problem. In the tripod model, two control paths can produce the same loss record while their final states are distinguishable. These are separate models with a common question.

## Papers

| Work | Read | Sources and checks |
| --- | --- | --- |
| **Two Photons from the Klein Bottle I** · 1.1 | [Reading edition](Two-Photons-I/Two-Photons-I-Reading-Edition-v1.1.pdf) · [Correction alone](Two-Photons-I/correction/Two-Photons-I-Correction.pdf) | [July original](Two-Photons-I/original/ssrn-7114138.pdf) · [Correction and checks](Two-Photons-I/correction/) |
| **II. A hidden half-translation and the lifting of integral flux in flat Klein-bottle bundles** · 1.0 | [Paper](Two-Photons-II/Two-Photons-II-v1.0.pdf) | [LaTeX](Two-Photons-II/Two-Photons-II-v1.0.tex) · [Checks](verification/checks-II/) |
| **III. Detecting the half-translation at zero Maxwell flux** · 1.0 | [Paper](Two-Photons-III/Two-Photons-III-v1.0.pdf) | [LaTeX](Two-Photons-III/Two-Photons-III-v1.0.tex) · [Checks](verification/checks-III/) |
| **Entropic Clocks Bound Non-Abelian Gauge Curvature** · 1.1 | [Reading edition](Entropic-Clocks/Entropic-Clocks-v1.1.pdf) · [SSRN](https://ssrn.com/abstract=7154998) | [July original](Entropic-Clocks/original/ssrn-7154998.pdf) · [Guide](Entropic-Clocks/reading-edition/Guide.tex) |
| **When a tripod loss clock misses a reflection** · Supplement 1.0 | [Supplement](Entropic-Clocks/tripod-supplement/Tripod-Clock.pdf) | [LaTeX, script and data](Entropic-Clocks/tripod-supplement/) |

**Reading Part I.** The [July preprint](https://ssrn.com/abstract=7114138) is reproduced unchanged on PDF pages 2–28. Read the correction on pages 29–34 before relying on its claims about the symmetry group, twisted cohomology, defect core or tension. The correction takes precedence.

For **algebraic topology**, start with Part II, Section 4. It distinguishes existence of a flux lift from identification of different lifts. For **finite holonomy**, start with Part III, Sections 3–5. Its geometric embedding is kinematic. Appendix B specifies the assumptions behind the obstruction to a static vacuum.

## Exploratory working notes

A side project on [time-bin records and resonant-mode routing](working-notes/) grew out of the oscillator example in Part III. The notes document idealized models, their limits, and reproducible checks.

- [Time-Bin Records of a Phase Kick with Resonant Ancillas](working-notes/resonant-readout/resonant-readout-v0.7.pdf) · Steffen Rentschler. Sequential resonator taps distinguish early and late phase kicks that leave identical final system states.
- [An Addressable Hypercube Router for Resonant Quantum Modes](working-notes/cube-echo/quantum-router-v0.5.pdf) · Steffen Rentschler. A quantum routing model compares phase-mask control with parallel exchange and tests a time-bin phase calibration through Bell-state fidelity.

## A numerical example

![Loss records for a smooth control and a midpoint reset](Entropic-Clocks/tripod-supplement/loss.png)

At damping 0.3 in the units of the supplement, the smooth control separates the two loss curves by up to 8.40 percentage points. The shaped pulse resets the bright and excited amplitudes at the midpoint. The curves then coincide analytically, while the final readouts are approximately +0.838 and −0.838. The [curves](Entropic-Clocks/tripod-supplement/curves.csv) are simulated. The tripod does not realize the higher-form theory of Part III.

## Reproduce the checks

From the repository root with Python 3.12 in a virtual environment, run

```sh
python -m pip install -r requirements.txt
python verification/run.py
```

[Reproduction guide](documentation/reproduction.md) · [Version history](CHANGELOG.md) · [Citation metadata](CITATION.cff)

## Status and citation

These manuscripts are offered for independent scrutiny. AI systems assisted with drafting, calculations, programming and critical review. Agreement among models and successful computational checks do not establish correctness or priority. No independent peer review is claimed.

Cite the individual manuscript by title and version. For an exact computational snapshot include the Git commit. Repository versions describe the files here and do not imply that SSRN has posted a revision. No repository-wide licence has been selected.
