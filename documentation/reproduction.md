# Reproduction guide

Run all commands from the repository root. The reference environment used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0 and PyMuPDF 1.26.6. Keep Python assertions enabled.

## Checks

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verification/run.py
```

On Windows use `.venv\Scripts\activate` in Command Prompt. The runner uses temporary working directories. It compares algebraic script output with the matching text files after stripping outer whitespace. For tripod floating-point results and CSV values it allows absolute error 1e-10 and relative error 1e-9. It also compares the rendered pages of both reading editions against their July originals and checks the appended tripod supplement.

| Location | What to inspect |
| --- | --- |
| [Part I](../Two-Photons-I/correction/) | Matrix identities and fixed-set checks. The copy of verify.py in Part II is identical so each can be used separately. |
| [Part II](../verification/checks-II/) | Mapping tori, transport, finite cochains and marked examples. |
| [Part III](../verification/checks-III/) | Cellular Smith forms, state counts, surface insertion and cochain examples. Keep cellular.py alongside the other scripts. |
| [Part IV](../Part-IV-Casimir/) | Reflection traces, holonomy, winding sums and the spinor determinant. Floating-point comparisons use the tripod tolerances. |
| [Tripod](../Entropic-Clocks/tripod-supplement/) | check.py integrates the model and writes curves.csv. results.txt records the expected output. The loss figure is supplied in PDF and PNG. |

Fourteen script runs include the shared check twice. They test selected consequences of the arguments. They cannot verify every proof, the choice of physical model or experimental feasibility.

## Rebuild the papers

Install pdfLaTeX with Latin Modern, AMS packages, microtype, booktabs, fancyhdr, xcolor, graphicx and hyperref. After installing the Python requirements, run

```sh
python verification/build.py
python verification/run.py
```

The build replaces the generated PDFs. It compiles each LaTeX source twice, then assembles both reading editions with bookmarks and internal links. The July papers are input PDFs. The guides, correction and supplement have LaTeX sources here. The tripod figure is an input as well. PDF metadata and rendering can vary across TeX installations.

To verify the distributed files before a rebuild, use `sha256sum -c documentation/SHA256SUMS` from the root on systems with GNU coreutils.
