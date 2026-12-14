# Two photons and a determinant character
Review freeze 0.2, 14 December 2026. Research draft awaiting independent human review.

The new section 4 calculation rules out every Pin+ structure for the smooth three-spectator quotient. Section 2 identifies the geometric pairing. Section 5 records the open question for larger linear holonomy groups. The scope excludes both radar and resonator proposals.

Compile Paired.tex twice with pdflatex. With Python 3, NumPy and SciPy, run in order:

    python3 pair.py
    python3 shift.py
    python3 selective.py
    python3 cup.py

Compare combined stdout with results.txt. The last check computes cup products from ordered triangles on the base Klein bottle. The section and pullback argument in the text transfers this calculation to the full space. The selective script includes extra checks on an earlier interferometer design.
