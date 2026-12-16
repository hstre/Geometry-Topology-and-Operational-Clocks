# Why we tested the spectrum

The original question was whether the geometry could predict an absolute dimensionless gauge coupling. No measured target was used for the calculation. The following counterexample concerns the original Klein bottle times a five-torus, before passing to the mapping tori.

With fixed eleven-dimensional normalization, no background fields, five-torus volume $W$, Klein-bottle area $YZ$ and cover period $2Z$, the diagonal tree-level inverse squared couplings in the stated geometric charge basis are

$$
K_{KK}=\frac{YZW}{2\kappa_{11}^2}(Z/\pi)^2,\qquad
K_C=\frac{YZW}{2\kappa_{11}^2 T_{M2}^2(YZ)^2}.
$$

Scaling $W$ at fixed $Y,Z$ rescales both coefficients. Even a specified ratio leaves a common scale. This does not identify an electromagnetic photon. The $C_{\mu yz}$ vector here differs from the mixed $C_{\mu yh}$ of Part III. The [correction to Part I](../Two-Photons-I/correction/) explains the distinction. No claim about protected masses follows from a zero-mode lattice alone.

For a separate fixed-shape uniform rescaling by $e^x$, a truncated four-dimensional Einstein-frame potential with internal four-form flux and a negative free Casimir term has the form

$$
U=B e^{-15x}-A e^{-18x},\qquad A,B>0.
$$

At stationarity its second derivative is $-54A e^{-18x}$. The truncation has no volume minimum. The ordinary harmonic top form is absent on this connected closed nonorientable product. The volume test does not cover backreaction or flux-dependent quantum corrections. Run `python couplings.py` with SymPy for the rank, parity and scaling checks.

The next question was whether information lost by harmonic reduction could reappear in massive spectra. The [note](README.md) compares matched rectangular geometries. Its result concerns free fields. Shape stability, a complete interacting spectrum and independent external review remain open.

## Literature and provenance

Search on 16 December 2026 covered the terms amphidicosms, B3/B4, coexact one-forms, flat manifold multiplicities, Klein spaces with flips, nonorientable Casimir energy and Pin+ supergravity. See the sources in the note. Existing results already establish scalar spectral distinction and general trace methods. We did not locate an explicit presentation of all the matched field comparisons together. This limited search cannot establish priority.

AI-assisted working material. ChatGPT drafted the synthesis and ran the included checks. Earlier separate coupling analyses from Claude and Gemini informed the question. They have not reviewed this note. The branch does not revise Parts I–IV.
