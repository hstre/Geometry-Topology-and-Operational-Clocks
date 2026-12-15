# Two Photons IV 0.16

The manuscript compares JHEP 01 (2026) 099, Eqs. (4.54) and (4.60), in Section 5. Check the external action, determinant of the transverse transformation and parity of the three-form. The July erratum concerns Section 5 of that article. This draft has not been confirmed by the authors of the cited paper.

Run from the extracted folder with Python 3 and LaTeX.

    python3 -m pip install numpy scipy
    python3 pin.py
    python3 comparison.py
    OPENBLAS_NUM_THREADS=1 python3 holonomy.py
    python3 spectrum.py
    pdflatex Two-Photons-IV.tex
    pdflatex Two-Photons-IV.tex

Compare to the corresponding .txt files up to rounding. comparison.py counts tensor components directly and cross-checks by algebraically removing the two trivial external light-cone axes. The last row is a character control. holonomy.py tests the theorem on reversing matrices. spectrum.py checks the winding computation. These tests do not establish which conventions another author intended.

Version 0.16 integrates the spinor proof after Proposition 1 and the supersymmetric and exterior-power checks in Section 5. pin.py tests both signs of a representative lift in 328 cases with a determinant tolerance of 1e-10. The last digits may vary by platform.

## Research status

Independent specialist review is pending. The authors of the original paper have been contacted. The [erratum](https://doi.org/10.1007/JHEP07(2026)191) addresses Section 5 and related numerical summaries. Our comparison concerns the illustrative Klein-bottle calculation in Section 4.4. No priority claim is made.

A fixed spinor for each reversing element need not be common to the group. Equality with half the orientation-cover energy leaves the absolute energy undetermined.

## AI-assisted cross-checks

Claude reported checking draft 0.15 and its addendum before integration into 0.16. It reproduced the three original reference outputs and observed only last-digit variation in pin.py. Claude also reported 2,000 tests in a separate Clifford representation using both lift signs and varying the reflection axis, with maximum determinant discrepancy around 4e-13. That separate implementation is unavailable here. The included pin.py runs 328 cases.

Claude reviewed the weight multiplicities, the determinant sign in Hodge duality and the supersymmetric massless count. These are model-assisted checks. External assessment of the physical conventions and novelty remains open.
